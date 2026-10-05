package main

import (
	"os"
	"path/filepath"
	"testing"

	bls "github.com/consensys/gnark-crypto/ecc/bls12-381"
	"github.com/consensys/gnark-crypto/ecc/bls12-381/fr"
)

func TestCharacteristicProductTree(t *testing.T) {
	for _, n := range []int{0, 1, 31, 32, 33, 65, 257, 1001} {
		roots := make([]fr.Element, n)
		for i := range roots {
			roots[i].SetUint64(uint64(i % 71))
		}
		poly := characteristicPolynomial(roots)
		if len(poly) != n+1 || !poly[n].IsOne() {
			t.Fatalf("bad polynomial degree %d", n)
		}
		for _, z := range []uint64{0, 3, 71, 999999} {
			var x, want, d fr.Element
			x.SetUint64(z)
			want.SetOne()
			for i := range roots {
				d.Sub(&x, &roots[i])
				want.Mul(&want, &d)
			}
			got := polynomialValue(poly, x)
			if !got.Equal(&want) {
				t.Fatalf("product tree n=%d z=%d", n, z)
			}
		}
	}
}

func TestPreparedKZHMatchesOriginal(t *testing.T) {
	for _, nv := range []int{0, 1, 4, 5, 7, 9} {
		srs, err := setup(nv)
		if err != nil {
			t.Fatal(err)
		}
		poly := randomPolynomial(nv)
		c, aux, err := commit(srs, poly)
		if err != nil {
			t.Fatal(err)
		}
		prepared, err := preparePolynomial(srs, poly, c, aux)
		if err != nil {
			t.Fatal(err)
		}
		verifier, err := prepareVerifier(srs, []kzh4Commitment{c}, [][]bls.G1Affine{aux.DX})
		if err != nil {
			t.Fatal(err)
		}
		for q := 0; q < 4; q++ {
			point := randomPoint(nv)
			if q == 0 {
				point = make([]fr.Element, nv)
			}
			want := poly.evaluate(point)
			o, got, err := prepared.openPrepared(srs, point)
			if err != nil {
				t.Fatal(err)
			}
			if !got.Equal(&want) {
				t.Fatalf("wrong prepared evaluation nv=%d", nv)
			}
			old, err := open(srs, point, aux, poly)
			if err != nil {
				t.Fatal(err)
			}
			if !sameDX(o.DX, old.DX) || !sameDX(o.DY, old.DY) || !sameDX(o.DZ, old.DZ) {
				t.Fatal("opening differs from original")
			}
			if err := verify(srs, point, &want, c, o); err != nil {
				t.Fatal(err)
			}
			if err := verifier.verify(0, point, want, c, o); err != nil {
				t.Fatal(err)
			}
			// Repeated checks exercise the mutable gnark fixed-pairing API.
			if err := parallelTables(4, 4, func(int) error { return verifier.verify(0, point, want, c, o) }); err != nil {
				t.Fatal(err)
			}
			bad := want
			var one fr.Element
			one.SetOne()
			bad.Add(&bad, &one)
			if verifier.verify(0, point, bad, c, o) == nil {
				t.Fatal("accepted wrong value")
			}
			badC := c
			badC.C.Neg(&badC.C)
			if verifier.verify(0, point, want, badC, o) == nil {
				t.Fatal("accepted wrong commitment")
			}
			for _, field := range []string{"DX", "DY", "DZ"} {
				badO := o
				switch field {
				case "DX":
					badO.DX = append([]bls.G1Affine(nil), o.DX...)
					badO.DX[0].Neg(&badO.DX[0])
				case "DY":
					badO.DY = append([]bls.G1Affine(nil), o.DY...)
					badO.DY[0].Neg(&badO.DY[0])
				case "DZ":
					badO.DZ = append([]bls.G1Affine(nil), o.DZ...)
					badO.DZ[0].Neg(&badO.DZ[0])
				}
				if verifier.verify(0, point, want, c, badO) == nil {
					t.Fatalf("accepted altered %s", field)
				}
			}
		}
	}
}

func TestUnivariateReduction(t *testing.T) {
	poly := randomPolynomial(9)
	for _, n := range []uint64{0, 1, 2, 999999} {
		var z fr.Element
		z.SetUint64(n)
		point, denom, err := univariatePoint(z, 9)
		if err != nil {
			t.Fatal(err)
		}
		got := poly.evaluate(point)
		got.Mul(&got, &denom)
		want := polynomialValue(poly.evaluations, z)
		if !got.Equal(&want) {
			t.Fatal("bad univariate reduction")
		}
	}
	var minusOne fr.Element
	minusOne.SetOne().Neg(&minusOne)
	if _, _, err := univariatePoint(minusOne, 9); err == nil {
		t.Fatal("accepted zero denominator")
	}
}

func TestPreparedCacheBinding(t *testing.T) {
	srs, _ := setup(5)
	poly := randomPolynomial(5)
	c, aux, err := commit(srs, poly)
	if err != nil {
		t.Fatal(err)
	}
	path := filepath.Join(t.TempDir(), "cache")
	binding := [32]byte{1, 2, 3}
	if err := writeLSHCache(path, binding, c, aux); err != nil {
		t.Fatal(err)
	}
	got, a, err := readLSHCache(path, binding, srs)
	if err != nil {
		t.Fatal(err)
	}
	if !got.C.Equal(&c.C) || !sameDX(a.DXY, aux.DXY) {
		t.Fatal("cache roundtrip")
	}
	if _, _, err := readLSHCache(path, [32]byte{4}, srs); err == nil {
		t.Fatal("accepted stale binding")
	}
	b, _ := os.ReadFile(path)
	b[100] ^= 1
	os.WriteFile(path, b, 0600)
	if _, _, err := readLSHCache(path, binding, srs); err == nil {
		t.Fatal("accepted corrupted cache")
	}
}

func TestLSHBoundsAndFloor(t *testing.T) {
	for _, test := range [][3]int64{{-9, 8, -2}, {-8, 8, -1}, {-1, 8, -1}, {0, 8, 0}, {7, 8, 0}, {8, 8, 1}} {
		if floorDiv(test[0], test[1]) != test[2] {
			t.Fatal(test)
		}
	}
	p := lshProfile{Version: "lsh-farness-v1", Family: "integer_uniform", N: 100000, Dimension: 128, Tables: 16, Hashes: 16, Width: 32768, Seed: 7, CoordBits: 8, ProjectionBits: 8}
	if err := p.fillBounds(); err != nil {
		t.Fatal(err)
	}
	if p.Offset != "64" || p.Base != "256" || p.PaddedLength != 131072 {
		t.Fatal(p)
	}
	q := make([]int64, 128)
	q[0] = 128
	if validateLSHQuery(p, q) == nil {
		t.Fatal("accepted out-of-range query")
	}
	p.Hashes = 17
	if p.fillBounds() == nil {
		t.Fatal("accepted overflowing legacy label profile")
	}
}

func TestFixedBasisMSM(t *testing.T) {
	_, _, base, _ := bls.Generators()
	for _, n := range []int{1, 7, 8, 9, 16, 32, 65} {
		points := bls.BatchScalarMultiplicationG1(&base, randomPoint(n))
		fixed := newFixedBasisMSM(points)
		for round := 0; round < 4; round++ {
			scalars := randomPoint(n)
			if round == 0 {
				scalars = make([]fr.Element, n)
			}
			if round == 1 {
				for i := range scalars {
					scalars[i].SetOne().Neg(&scalars[i])
				}
			}
			got, err := fixed.evaluate(scalars)
			if err != nil {
				t.Fatal(err)
			}
			want, err := msmG1(points, scalars)
			if err != nil {
				t.Fatal(err)
			}
			if !got.Equal(&want) {
				t.Fatalf("fixed MSM differs, n=%d round=%d", n, round)
			}
		}
	}
}
