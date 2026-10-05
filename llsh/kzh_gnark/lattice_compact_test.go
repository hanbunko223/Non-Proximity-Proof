package main

import (
	"encoding/binary"
	"os"
	"path/filepath"
	"testing"

	bls "github.com/consensys/gnark-crypto/ecc/bls12-381"
)

func TestLatticeCompactRoundTripAndBinding(t *testing.T) {
	for _, n := range []int{4, 5, 7} {
		srs, err := setup(n)
		if err != nil {
			t.Fatal(err)
		}
		p := randomPolynomial(n)
		point := randomPoint(n)
		value := p.evaluate(point)
		c, aux, err := commit(srs, p)
		if err != nil {
			t.Fatal(err)
		}
		o, err := open(srs, point, aux, p)
		if err != nil {
			t.Fatal(err)
		}
		other, otherAux, err := commit(srs, randomPolynomial(n))
		if err != nil {
			t.Fatal(err)
		}
		v, err := prepareVerifier(srs, []kzh4Commitment{c, other}, [][]bls.G1Affine{aux.DX, otherAux.DX})
		if err != nil {
			t.Fatal(err)
		}
		path := filepath.Join(t.TempDir(), "compact.bin")
		if err := writeLatticeCompact(path, o); err != nil {
			t.Fatal(err)
		}
		decodedC, decodedO, err := v.readLatticeCompact(path, 0)
		if err != nil {
			t.Fatal(err)
		}
		if err := v.verify(0, point, value, decodedC, decodedO); err != nil {
			t.Fatal(err)
		}
		if err := verify(srs, point, &value, decodedC, decodedO); err != nil {
			t.Fatal(err)
		}
		wrongC, wrongO, err := v.readLatticeCompact(path, 1)
		if err != nil {
			t.Fatal(err)
		}
		if v.verify(1, point, value, wrongC, wrongO) == nil {
			t.Fatal("other snapshot commitment accepted")
		}
		if _, err := prepareVerifier(srs, []kzh4Commitment{c}, [][]bls.G1Affine{otherAux.DX}); err == nil {
			t.Fatal("inconsistent static C/DX accepted")
		}
		for _, id := range []int{-1, 2} {
			if _, _, err := v.readLatticeCompact(path, id); err == nil {
				t.Fatal("invalid table accepted")
			}
		}
		raw, err := os.ReadFile(path)
		if err != nil {
			t.Fatal(err)
		}
		fullPath := filepath.Join(t.TempDir(), "full.bin")
		if err := writeArtifact(fullPath, c, o); err != nil {
			t.Fatal(err)
		}
		full, err := os.ReadFile(fullPath)
		if err != nil {
			t.Fatal(err)
		}
		if len(full)-len(raw) != 48+4+48*srs.DegreeX {
			t.Fatal("unexpected static-byte savings")
		}
		// Length prechecks prevent allocations controlled by untrusted headers.
		dyLength, dzLength := 8, 8+4+48*srs.DegreeY
		final := dzLength + 4 + 48*srs.DegreeZ
		// A valid uncompressed point cannot cross its compressed component's
		// boundary, even if it fits in the complete file's byte budget.
		for _, component := range []int{dyLength, dzLength} {
			bad := append([]byte(nil), raw...)
			point := o.DY[0]
			if component == dzLength {
				point = o.DZ[0]
			}
			uncompressed := point.RawBytes()
			copy(bad[component+4:], uncompressed[:])
			if err := os.WriteFile(path, bad, 0644); err != nil {
				t.Fatal(err)
			}
			if _, _, err := v.readLatticeCompact(path, 0); err == nil {
				t.Fatal("uncompressed compact point accepted")
			}
		}
		for _, offset := range []int{dyLength, dzLength, final, final + 8} {
			bad := append([]byte(nil), raw...)
			binary.BigEndian.PutUint32(bad[offset:offset+4], 0xffffffff)
			if err := os.WriteFile(path, bad, 0644); err != nil {
				t.Fatal(err)
			}
			if _, _, err := v.readLatticeCompact(path, 0); err == nil {
				t.Fatal("malformed dimensions accepted")
			}
		}
		for _, bad := range [][]byte{raw[:0], raw[:7], raw[:len(raw)-1], append(append([]byte(nil), raw...), 0)} {
			if err := os.WriteFile(path, bad, 0644); err != nil {
				t.Fatal(err)
			}
			if _, _, err := v.readLatticeCompact(path, 0); err == nil {
				t.Fatal("malformed size accepted")
			}
		}
		bad := append([]byte(nil), raw...)
		for i := final + 16; i < final+16+32; i++ {
			bad[i] = 0xff
		}
		if err := os.WriteFile(path, bad, 0644); err != nil {
			t.Fatal(err)
		}
		if _, _, err := v.readLatticeCompact(path, 0); err == nil {
			t.Fatal("noncanonical field value accepted")
		}
	}
}
