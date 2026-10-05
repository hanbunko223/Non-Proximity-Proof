package main

import (
	"math/big"
	"math/bits"
	"testing"
)

func TestLatticeWeightedSelection(t *testing.T) {
	weights := []int{7, 5, 3, 4, 2, 3}
	h := &latticeHasher{Tables: make([]latticeTableProfile, len(weights))}
	for i, w := range weights {
		h.Tables[i].Weight = w
	}
	for threshold := 1; threshold <= 25; threshold++ {
		h.Profile.Threshold = threshold
		for mask := 0; mask < 1<<len(weights); mask++ {
			empty := make([]bool, len(weights))
			score := 0
			for i, w := range weights {
				empty[i] = mask&(1<<i) != 0
				if empty[i] {
					score += w
				}
			}
			chosen, gotScore := selectedLatticeTables(h, empty)
			if gotScore != score {
				t.Fatal("score mismatch")
			}
			if score < threshold {
				if chosen != nil {
					t.Fatal("accepted below threshold")
				}
				continue
			}
			best := len(weights) + 1
			for subset := 0; subset < 1<<len(weights); subset++ {
				if subset & ^mask != 0 {
					continue
				}
				sum := 0
				for i, w := range weights {
					if subset&(1<<i) != 0 {
						sum += w
					}
				}
				if sum >= threshold && bits.OnesCount(uint(subset)) < best {
					best = bits.OnesCount(uint(subset))
				}
			}
			if len(chosen) != best {
				t.Fatal("nonminimal opening count")
			}
			sum, last := 0, -1
			for _, i := range chosen {
				if i <= last || !empty[i] {
					t.Fatal("duplicate or nonempty table")
				}
				last = i
				sum += weights[i]
			}
			if sum < threshold {
				t.Fatal("insufficient selected weight")
			}
		}
	}
}

func TestLatticeWidePacking(t *testing.T) {
	var key latticeKey
	expected := new(big.Int)
	for i := 0; i < 32; i++ {
		v := uint64((i * 11) % 64)
		if err := key.append(v, 6*i, 6); err != nil {
			t.Fatal(err)
		}
		expected.Or(expected, new(big.Int).Lsh(new(big.Int).SetUint64(v), uint(6*i)))
	}
	if err := key.append(13, 192, 4); err != nil {
		t.Fatal(err)
	}
	expected.Or(expected, new(big.Int).Lsh(big.NewInt(13), 192))
	value, err := key.scalar()
	if err != nil {
		t.Fatal(err)
	}
	if value.String() != expected.String() || expected.BitLen() <= 128 {
		t.Fatal("wide label lost bits")
	}
	for _, args := range [][3]int{{64, 0, 6}, {1, 239, 1}, {1, 0, 32}} {
		if err := key.append(uint64(args[0]), args[1], args[2]); err == nil {
			t.Fatal("overflow accepted")
		}
	}
}
