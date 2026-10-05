package main

import (
	"errors"
	"math/bits"

	bls "github.com/consensys/gnark-crypto/ecc/bls12-381"
	"github.com/consensys/gnark-crypto/ecc/bls12-381/fr"
)

// A fixed-basis MSM uses query-independent subset sums of groups of 8 points.
// Each scalar bit selects one sum per group. This avoids hundreds of tiny
// Pippenger worker launches for every query, at the cost of preprocessing RAM.
// The arithmetic identity is sum_i s_i P_i = sum_b 2^b sum_i bit_b(s_i) P_i.
type fixedBasisMSM struct {
	length int
	groups [][]bls.G1Affine
}

func newFixedBasisMSM(points []bls.G1Affine) *fixedBasisMSM {
	m := &fixedBasisMSM{length: len(points)}
	for start := 0; start < len(points); start += 8 {
		n := len(points) - start
		if n > 8 {
			n = 8
		}
		table := make([]bls.G1Jac, 1<<n)
		for mask := 1; mask < len(table); mask++ {
			bit := bits.TrailingZeros(uint(mask))
			table[mask] = table[mask&(mask-1)]
			table[mask].AddMixed(&points[start+bit])
		}
		m.groups = append(m.groups, bls.BatchJacobianToAffineG1(table))
	}
	return m
}

func (m *fixedBasisMSM) evaluate(scalars []fr.Element) (bls.G1Affine, error) {
	var out bls.G1Affine
	if len(scalars) != m.length {
		return out, errors.New("fixed-basis MSM length mismatch")
	}
	words := make([][4]uint64, len(scalars))
	for i := range scalars {
		words[i] = scalars[i].Bits()
	}
	var acc bls.G1Jac
	for bit := fr.Bits - 1; bit >= 0; bit-- {
		acc.DoubleAssign()
		for g, table := range m.groups {
			n := m.length - g*8
			if n > 8 {
				n = 8
			}
			mask := 0
			for j := 0; j < n; j++ {
				mask |= int((words[g*8+j][bit/64]>>uint(bit%64))&1) << j
			}
			if mask != 0 {
				acc.AddMixed(&table[mask])
			}
		}
	}
	out.FromJacobian(&acc)
	return out, nil
}
