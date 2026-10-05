package main

import (
	"bufio"
	"encoding/json"
	"errors"
	"fmt"
	"math/big"
	"math/bits"
	"os"
	"path/filepath"
	"strconv"
	"strings"
	"sync"

	"github.com/consensys/gnark-crypto/ecc/bls12-381/fr"
	"github.com/consensys/gnark-crypto/ecc/bls12-381/fr/fft"
)

type lshProfile struct {
	Version        string `json:"protocol_version"`
	N              int    `json:"N"`
	Dimension      int    `json:"dimension"`
	Tables         int    `json:"tables"`
	Hashes         int    `json:"hashes_per_table"`
	Width          int64  `json:"bucket_width"`
	Seed           uint64 `json:"seed"`
	CoordBits      int    `json:"coordinate_bit_width"`
	ProjectionBits int    `json:"projection_coefficient_bit_width"`
	Family         string `json:"projection_family"`
	Offset         string `json:"bucket_offset"`
	Base           string `json:"label_packing_base"`
	BucketMin      string `json:"bucket_min"`
	BucketMax      string `json:"bucket_max"`
	BucketBits     int    `json:"bucket_index_bit_width"`
	MaxLabel       string `json:"maximum_encoded_label"`
	PaddedLength   int    `json:"polynomial_commitment_padded_length"`
}

func floorDiv(n, d int64) int64 {
	q := n / d
	if n < 0 && n%d != 0 {
		q--
	}
	return q
}

func (p lshProfile) bounds() (int64, int64, int, error) {
	if p.Version != "lsh-farness-v1" || p.Family != "integer_uniform" || p.N < 1 || p.N > 1<<26 || p.Dimension < 1 || p.Dimension > 4096 || p.Tables < 1 || p.Tables > 64 || p.Hashes < 1 || p.Hashes > 128 || p.Width < 1 || p.Width > 1<<40 || p.CoordBits < 1 || p.CoordBits > 16 || p.ProjectionBits < 1 || p.ProjectionBits > 16 {
		return 0, 0, 0, errors.New("unsupported LSH profile")
	}
	x, r := int64(1)<<(p.CoordBits-1), int64(1)<<(p.ProjectionBits-1)
	minProd := -x * (r - 1)
	if -(x-1)*r < minProd {
		minProd = -(x - 1) * r
	}
	lo := floorDiv(int64(p.Dimension)*minProd, p.Width)
	hi := floorDiv(int64(p.Dimension)*x*r+p.Width-1, p.Width)
	b := bits.Len64(uint64(hi - lo))
	// This path deliberately accepts only injective labels supported by v1's u128.
	if b*p.Hashes > 128 {
		return 0, 0, 0, errors.New("v1 label packing exceeds 128 bits")
	}
	return lo, hi, b, nil
}

func (p *lshProfile) fillBounds() error {
	lo, hi, b, err := p.bounds()
	if err != nil {
		return err
	}
	p.Offset, p.BucketMin, p.BucketMax = strconv.FormatInt(-lo, 10), strconv.FormatInt(lo, 10), strconv.FormatInt(hi, 10)
	p.Base = new(big.Int).Lsh(big.NewInt(1), uint(b)).String()
	p.BucketBits = b
	max := new(big.Int)
	for j := 0; j < p.Hashes; j++ {
		max.Add(max, new(big.Int).Lsh(big.NewInt(hi-lo), uint(j*b)))
	}
	p.MaxLabel = max.String()
	p.PaddedLength = 1 << bits.Len(uint(p.N))
	return nil
}

func readLSHProfile(snapshot string) (lshProfile, []byte, error) {
	var p lshProfile
	raw, err := os.ReadFile(filepath.Join(snapshot, "metadata.json"))
	if err != nil {
		return p, nil, err
	}
	if err = json.Unmarshal(raw, &p); err != nil {
		return p, nil, err
	}
	expected := p
	if err = expected.fillBounds(); err != nil {
		return p, nil, err
	}
	if p.Offset != expected.Offset || p.Base != expected.Base || p.PaddedLength != expected.PaddedLength || p.BucketBits != expected.BucketBits || p.MaxLabel != expected.MaxLabel || p.BucketMin != expected.BucketMin || p.BucketMax != expected.BucketMax {
		return p, nil, errors.New("snapshot encoding bounds mismatch")
	}
	return p, raw, nil
}

type lshProjection struct {
	R []int64
	B int64
}

func splitmix(s *uint64) uint64 {
	*s += 0x9e3779b97f4a7c15
	z := *s
	z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9
	z = (z ^ (z >> 27)) * 0x94d049bb133111eb
	return z ^ (z >> 31)
}

func makeLSHProjections(p lshProfile) [][]lshProjection {
	s := p.Seed ^ 0x4c53484641524e45
	proj := make([][]lshProjection, p.Tables)
	for t := range proj {
		proj[t] = make([]lshProjection, p.Hashes)
		for j := range proj[t] {
			v := &proj[t][j]
			v.R = make([]int64, p.Dimension)
			for d := range v.R {
				v.R[d] = -(int64(1) << (p.ProjectionBits - 1)) + int64(splitmix(&s)%(uint64(1)<<p.ProjectionBits))
			}
			v.B = int64(splitmix(&s) % uint64(p.Width))
		}
	}
	return proj
}

func validateLSHQuery(p lshProfile, q []int64) error {
	if len(q) != p.Dimension {
		return errors.New("query dimension mismatch")
	}
	limit := int64(1) << (p.CoordBits - 1)
	for _, v := range q {
		if v < -limit || v >= limit {
			return errors.New("query coordinate outside declared range")
		}
	}
	return nil
}

func lshLabel(p lshProfile, proj []lshProjection, q []int64) fr.Element {
	// The profile is validated at initialization, and query bounds at request entry.
	offset, _ := strconv.ParseInt(p.Offset, 10, 64)
	var packed [32]byte
	for j, v := range proj {
		sum := v.B
		for d, r := range v.R {
			sum += r * q[d]
		}
		digit := uint64(floorDiv(sum, p.Width) + offset)
		pos := j * p.BucketBits
		for digit != 0 {
			packed[pos/8] |= byte(digit << uint(pos%8))
			digit >>= uint(8 - pos%8)
			pos = (pos/8 + 1) * 8
		}
	}
	v, err := fr.LittleEndian.Element(&packed)
	if err != nil {
		panic(err)
	} // <=128 bits, hence always canonical in Fr.
	return v
}

func univariatePoint(z fr.Element, variables int) ([]fr.Element, fr.Element, error) {
	powers, denominators := make([]fr.Element, variables), make([]fr.Element, variables)
	var one, denominator fr.Element
	one.SetOne()
	denominator.SetOne()
	power := z
	for i := range powers {
		powers[i] = power
		denominators[i].Add(&one, &power)
		if denominators[i].IsZero() {
			return nil, denominator, errors.New("unsupported univariate-to-MLE denominator")
		}
		denominator.Mul(&denominator, &denominators[i])
		power.Square(&power)
	}
	inverses := fr.BatchInvert(denominators)
	point := make([]fr.Element, variables)
	for i := range point {
		point[variables-1-i].Mul(&powers[i], &inverses[i])
	}
	return point, denominator, nil
}

func readLSHDatabase(path string, p lshProfile) ([]int16, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	s := bufio.NewScanner(f)
	s.Buffer(make([]byte, 65536), 1<<20)
	data := make([]int16, 0, p.N*p.Dimension)
	limit := int64(1) << (p.CoordBits - 1)
	for s.Scan() {
		for _, word := range strings.Fields(strings.ReplaceAll(s.Text(), ",", " ")) {
			v, err := strconv.ParseInt(word, 10, 16)
			if err != nil || v < -limit || v >= limit {
				return nil, fmt.Errorf("database coordinate outside declared range: %s", word)
			}
			data = append(data, int16(v))
			if len(data) == p.N*p.Dimension {
				return data, nil
			}
		}
	}
	if err := s.Err(); err != nil {
		return nil, err
	}
	return nil, errors.New("not enough database coordinates")
}

var productDomains sync.Map

func multiplyPolynomials(a, b []fr.Element) []fr.Element {
	n := len(a) + len(b) - 1
	if len(a)*len(b) <= 1024 {
		out := make([]fr.Element, n)
		for i := range a {
			for j := range b {
				var x fr.Element
				x.Mul(&a[i], &b[j])
				out[i+j].Add(&out[i+j], &x)
			}
		}
		return out
	}
	size := 1 << bits.Len(uint(n-1))
	entry, ok := productDomains.Load(size)
	if !ok {
		entry, _ = productDomains.LoadOrStore(size, fft.NewDomain(uint64(size)))
	}
	domain := entry.(*fft.Domain)
	x, y := make([]fr.Element, size), make([]fr.Element, size)
	copy(x, a)
	copy(y, b)
	domain.FFT(x, fft.DIF, fft.WithNbTasks(1))
	domain.FFT(y, fft.DIF, fft.WithNbTasks(1))
	for i := range x {
		x[i].Mul(&x[i], &y[i])
	}
	domain.FFTInverse(x, fft.DIT, fft.WithNbTasks(1))
	return x[:n]
}

// Balanced product tree replaces the old quadratic coefficient construction.
// Every database label remains a root, including multiplicities.
func characteristicPolynomial(roots []fr.Element) []fr.Element {
	if len(roots) <= 32 {
		p := make([]fr.Element, len(roots)+1)
		p[0].SetOne()
		for n, root := range roots {
			p[n+1] = p[n]
			for i := n; i > 0; i-- {
				var v fr.Element
				v.Mul(&p[i], &root)
				p[i].Sub(&p[i-1], &v)
			}
			p[0].Mul(&p[0], &root).Neg(&p[0])
		}
		return p
	}
	mid := len(roots) / 2
	return multiplyPolynomials(characteristicPolynomial(roots[:mid]), characteristicPolynomial(roots[mid:]))
}

func polynomialValue(coeff []fr.Element, z fr.Element) fr.Element {
	var out fr.Element
	for i := len(coeff) - 1; i >= 0; i-- {
		out.Mul(&out, &z).Add(&out, &coeff[i])
	}
	return out
}
