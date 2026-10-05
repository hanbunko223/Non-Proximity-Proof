package main

// Public, query-independent E8-product profile. All packing uses 256-bit keys;
// the validated <240-bit bound also makes the map into BLS12-381 Fr injective.
import (
	"encoding/binary"
	"encoding/json"
	"errors"
	"fmt"
	"math"
	"math/bits"
	"os"
	"sort"

	"github.com/consensys/gnark-crypto/ecc/bls12-381/fr"
)

const latticeVersion = "lattice-weighted-kzh4-v1"

type latticeEncoding struct {
	Low        int64 `json:"coordinate_low"`
	High       int64 `json:"coordinate_high"`
	Bits       int   `json:"component_bits"`
	PackedBits int   `json:"packed_bits"`
	CosetBits  int   `json:"coset_bits"`
}
type latticeGroup struct {
	Start    int             `json:"start_table"`
	End      int             `json:"end_table"`
	Weight   int             `json:"weight"`
	Alpha    float64         `json:"alpha"`
	Encoding latticeEncoding `json:"encoding"`
}
type latticeProfile struct {
	Version        string         `json:"version"`
	Method         string         `json:"method"`
	Family         string         `json:"family"`
	N              int            `json:"database_rows"`
	Dimension      int            `json:"dimension"`
	InputDimension int            `json:"input_dimension"`
	Tables         int            `json:"tables"`
	Threshold      int            `json:"threshold"`
	RadiusSquared  int            `json:"radius_squared"`
	Seed           int            `json:"seed"`
	ProjectionSHA  string         `json:"projection_sha256"`
	Groups         []latticeGroup `json:"groups"`
}
type latticeTableProfile struct {
	Coeff    []float64 // projection column, then input coordinate
	Shifts   []float64
	Scale    float64
	Weight   int
	Encoding latticeEncoding
}
type latticeHasher struct {
	Profile latticeProfile
	Tables  []latticeTableProfile
}
type latticeKey [4]uint64

func (k latticeKey) less(other latticeKey) bool {
	for i := 3; i >= 0; i-- {
		if k[i] != other[i] {
			return k[i] < other[i]
		}
	}
	return false
}
func (k latticeKey) scalar() (fr.Element, error) {
	var raw [32]byte
	for j := range k {
		binary.LittleEndian.PutUint64(raw[j*8:], k[j])
	}
	return fr.LittleEndian.Element(&raw)
}
func (k *latticeKey) append(value uint64, position, width int) error {
	if width < 1 || width > 31 || position < 0 || position+width >= 240 || value>>uint(width) != 0 {
		return errors.New("lattice packing overflow")
	}
	i, shift := position/64, uint(position%64)
	k[i] |= value << shift
	if int(shift)+width > 64 {
		k[i+1] |= value >> (64 - shift)
	}
	return nil
}

func readLatticeHasher(profilePath, projectionsPath string) (*latticeHasher, error) {
	raw, err := os.ReadFile(profilePath)
	if err != nil {
		return nil, err
	}
	var p latticeProfile
	if err = json.Unmarshal(raw, &p); err != nil {
		return nil, err
	}
	if p.Version != "e8-product-empty-score-v1" || p.Family != "E8_product" || p.InputDimension != 128 || p.Dimension < 8 || p.Dimension > 32 || p.Dimension%8 != 0 || p.Tables < 1 || p.Tables > 128 || p.N < 1 || p.N > 1000000 || p.RadiusSquared != 49460 || p.Seed != 7 || (p.Method != "LLSH" && p.Method != "LFP" && p.Method != "LFP32") {
		return nil, errors.New("invalid frozen lattice profile")
	}
	data, err := os.ReadFile(projectionsPath)
	if err != nil {
		return nil, err
	}
	if len(data) != 16+8*(128*4096+4096) || string(data[:8]) != "LPROJ001" || binary.LittleEndian.Uint32(data[8:12]) != 128 || binary.LittleEndian.Uint32(data[12:16]) != 4096 {
		return nil, errors.New("invalid projection manifest format")
	}
	coeff := make([]float64, 128*4096)
	shifts := make([]float64, 4096)
	for i := range coeff {
		coeff[i] = math.Float64frombits(binary.LittleEndian.Uint64(data[16+8*i:]))
		if math.IsNaN(coeff[i]) || math.IsInf(coeff[i], 0) {
			return nil, errors.New("nonfinite coefficient")
		}
	}
	for i := range shifts {
		shifts[i] = math.Float64frombits(binary.LittleEndian.Uint64(data[16+8*(len(coeff)+i):]))
		if !(shifts[i] >= 0 && shifts[i] < 2) {
			return nil, errors.New("invalid shift")
		}
	}
	h := &latticeHasher{Profile: p, Tables: make([]latticeTableProfile, p.Tables)}
	next, maxScore := 0, 0
	for _, g := range p.Groups {
		if g.Start != next || g.End <= g.Start || g.End > p.Tables || g.Weight < 1 || g.Weight > 32767 || !(g.Alpha > 0) || math.IsInf(g.Alpha, 0) {
			return nil, errors.New("invalid table groups")
		}
		scale := g.Alpha * math.Sqrt(float64(p.RadiusSquared))
		low, high := math.Inf(1), math.Inf(-1)
		for j := 0; j < 128*p.Dimension; j++ {
			a, b := 0., 0.
			for _, c := range coeff[j*128 : (j+1)*128] {
				if c >= 0 {
					a += -128 * c
					b += 127 * c
				} else {
					a += 127 * c
					b += -128 * c
				}
			}
			low = math.Min(low, a/scale+shifts[j])
			high = math.Max(high, b/scale+shifts[j])
		}
		lo, hi := int64(math.Floor(low-2)), int64(math.Ceil(high+2))
		width := bits.Len64(uint64(hi - lo))
		expected := latticeEncoding{Low: lo, High: hi, Bits: width, PackedBits: width*p.Dimension + p.Dimension/8, CosetBits: p.Dimension / 8}
		if expected != g.Encoding || expected.PackedBits >= 240 || width < 1 || width > 31 {
			return nil, errors.New("invalid or noninjective encoding bounds")
		}
		for t := g.Start; t < g.End; t++ {
			h.Tables[t] = latticeTableProfile{Coeff: coeff[t*p.Dimension*128 : (t+1)*p.Dimension*128], Shifts: shifts[t*p.Dimension : (t+1)*p.Dimension], Scale: scale, Weight: g.Weight, Encoding: g.Encoding}
		}
		maxScore += (g.End - g.Start) * g.Weight
		next = g.End
	}
	if next != p.Tables || p.Threshold < 1 || p.Threshold > maxScore {
		return nil, errors.New("invalid threshold or missing tables")
	}
	return h, nil
}

// Exact nearest point in D8 for binary64 input; ties match the preserved C++
// decoder. Explicit float64 conversions forbid fused multiply/add changes.
func latticeDN(x []float64, shift float64) ([8]int64, float64) {
	var out [8]int64
	sum := int64(0)
	distance, largest, residualAt := 0., -1., 0.
	which := 0
	for j, v := range x {
		y := v - shift
		out[j] = int64(math.Floor(y + .5))
		sum += out[j]
		residual := y - float64(out[j])
		distance = float64(distance + float64(residual*residual))
		if math.Abs(residual) > largest {
			largest = math.Abs(residual)
			which = j
			residualAt = residual
		}
	}
	if sum%2 != 0 {
		if residualAt >= 0 {
			out[which]++
		} else {
			out[which]--
		}
		distance += 1 - 2*largest
	}
	return out, distance
}

func (h *latticeHasher) label(table int, q []int16) (latticeKey, error) {
	var key latticeKey
	var x [32]float64
	t := &h.Tables[table]
	m := h.Profile.Dimension
	for j := 0; j < m; j++ {
		sum := 0.
		c := t.Coeff[j*128 : (j+1)*128]
		for d, v := range q {
			sum = float64(sum + float64(float64(v)*c[d]))
		}
		x[j] = float64(sum/t.Scale) + t.Shifts[j]
	}
	cosets := uint64(0)
	for lo := 0; lo < m; lo += 8 {
		a, da := latticeDN(x[lo:lo+8], 0)
		b, db := latticeDN(x[lo:lo+8], .5)
		if db < da {
			a = b
			cosets |= 1 << uint(lo/8)
		}
		for j, v := range a {
			if v < t.Encoding.Low || v > t.Encoding.High {
				return key, errors.New("lattice coordinate outside declared range")
			}
			if err := key.append(uint64(v-t.Encoding.Low), (lo+j)*t.Encoding.Bits, t.Encoding.Bits); err != nil {
				return key, err
			}
		}
	}
	if err := key.append(cosets, m*t.Encoding.Bits, m/8); err != nil {
		return key, err
	}
	return key, nil
}

func latticeQuery(q []int64) ([]int16, error) {
	if len(q) != 128 {
		return nil, errors.New("query dimension mismatch")
	}
	out := make([]int16, 128)
	for i, v := range q {
		if v < -128 || v > 127 {
			return nil, errors.New("query coordinate outside signed-int8 range")
		}
		out[i] = int16(v)
	}
	return out, nil
}

func selectedLatticeTables(h *latticeHasher, empty []bool) ([]int, int) {
	ids := []int{}
	score := 0
	for t, yes := range empty {
		if yes {
			ids = append(ids, t)
			score += h.Tables[t].Weight
		}
	}
	if score < h.Profile.Threshold {
		return nil, score
	}
	sort.Slice(ids, func(i, j int) bool {
		a, b := ids[i], ids[j]
		if h.Tables[a].Weight != h.Tables[b].Weight {
			return h.Tables[a].Weight > h.Tables[b].Weight
		}
		return a < b
	})
	weight := 0
	count := 0
	for _, t := range ids {
		weight += h.Tables[t].Weight
		count++
		if weight >= h.Profile.Threshold {
			break
		}
	}
	ids = ids[:count]
	sort.Ints(ids)
	return ids, score
}

func latticeIndexPath(snapshot string, t int) string {
	return fmt.Sprintf("%s/prover_state/index_%d.bin", snapshot, t)
}
func writeLatticeIndex(path string, keys []latticeKey) error {
	sort.Slice(keys, func(i, j int) bool { return keys[i].less(keys[j]) })
	n := 0
	for _, k := range keys {
		if n == 0 || k != keys[n-1] {
			keys[n] = k
			n++
		}
	}
	raw := make([]byte, 8+32*n)
	binary.LittleEndian.PutUint64(raw, uint64(n))
	for i, k := range keys[:n] {
		for j, v := range k {
			binary.LittleEndian.PutUint64(raw[8+32*i+8*j:], v)
		}
	}
	return atomicWrite(path, raw)
}
func readLatticeIndex(path string, maxRows int) ([]latticeKey, error) {
	raw, err := os.ReadFile(path)
	if err != nil {
		return nil, err
	}
	if len(raw) < 8 || len(raw) > 8+32*maxRows {
		return nil, errors.New("invalid bucket index length")
	}
	n := binary.LittleEndian.Uint64(raw[:8])
	if n < 1 || n > uint64(maxRows) || uint64(len(raw)) != 8+32*n {
		return nil, errors.New("invalid bucket count")
	}
	out := make([]latticeKey, int(n))
	for i := range out {
		for j := range out[i] {
			out[i][j] = binary.LittleEndian.Uint64(raw[8+32*i+8*j:])
		}
		if i > 0 && !out[i-1].less(out[i]) {
			return nil, errors.New("index is not strictly sorted")
		}
	}
	return out, nil
}
