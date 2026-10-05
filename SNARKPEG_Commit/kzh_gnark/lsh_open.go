package main

// The prepared LSH path keeps the existing KZH4 commitment and proof format.
// Only database-dependent state is cached; no query or query opening is cached.

import (
	"bytes"
	"errors"
	"fmt"

	"github.com/consensys/gnark-crypto/ecc"
	bls "github.com/consensys/gnark-crypto/ecc/bls12-381"
	"github.com/consensys/gnark-crypto/ecc/bls12-381/fr"
)

func msmSerial(points []bls.G1Affine, scalars []fr.Element) (bls.G1Affine, error) {
	var out bls.G1Affine
	if len(points) != len(scalars) {
		return out, errors.New("MSM length mismatch")
	}
	_, err := out.MultiExp(points, scalars, ecc.MultiExpConfig{NbTasks: 1})
	return out, err
}

type preparedPolynomial struct {
	poly       multilinearPolynomial
	commitment kzh4Commitment
	aux        kzh4Aux
	byY        [][]bls.G1Affine
	fixedY     []*fixedBasisMSM
	fixedT     *fixedBasisMSM
	scratch    []fr.Element
}

func preparePolynomial(srs *kzh4SRS, poly multilinearPolynomial, c kzh4Commitment, aux kzh4Aux) (*preparedPolynomial, error) {
	if len(poly.evaluations) != srs.DegreeX*srs.DegreeY*srs.DegreeZ*srs.DegreeT || len(aux.DX) != srs.DegreeX || len(aux.DXY) != srs.DegreeX*srs.DegreeY {
		return nil, errors.New("prepared polynomial dimensions mismatch")
	}
	p := &preparedPolynomial{poly: poly, commitment: c, aux: aux, byY: make([][]bls.G1Affine, srs.DegreeY), scratch: make([]fr.Element, len(poly.evaluations)/2)}
	for y := range p.byY {
		p.byY[y] = make([]bls.G1Affine, srs.DegreeX)
		for x := range p.byY[y] {
			p.byY[y][x] = aux.DXY[x*srs.DegreeY+y]
		}
		p.fixedY = append(p.fixedY, newFixedBasisMSM(p.byY[y]))
	}
	p.fixedT = newFixedBasisMSM(srs.HT)
	return p, nil
}

// openPrepared makes one partial-evaluation pass, reusing table-local scratch.
// Calls for different tables are independent; calls for the same table are serialized.
func (p *preparedPolynomial) openPrepared(srs *kzh4SRS, point []fr.Element) (kzh4Opening, fr.Element, error) {
	var zero fr.Element
	split, err := splitInput(srs, point)
	if err != nil {
		return kzh4Opening{}, zero, err
	}
	dy := make([]bls.G1Affine, srs.DegreeY)
	eqX := eqEvals(split[0])
	for y := range dy {
		dy[y], err = p.fixedY[y].evaluate(eqX)
		if err != nil {
			return kzh4Opening{}, zero, err
		}
	}
	current := p.poly.evaluations
	bound := 0
	bind := func(r *fr.Element) {
		n := len(current) / 2
		var dst []fr.Element
		if bound == 0 {
			dst = p.scratch[:n]
		} else {
			dst = current[:n]
		}
		for i := range dst {
			var delta fr.Element
			delta.Sub(&current[i+n], &current[i]).Mul(&delta, r)
			dst[i].Add(&current[i], &delta)
		}
		current = dst
		bound++
	}
	for _, block := range split[:2] {
		for i := range block {
			bind(&block[i])
		}
	}
	dz := make([]bls.G1Affine, srs.DegreeZ)
	for z := range dz {
		dz[z], err = p.fixedT.evaluate(current[z*srs.DegreeT : (z+1)*srs.DegreeT])
		if err != nil {
			return kzh4Opening{}, zero, err
		}
	}
	for i := range split[2] {
		bind(&split[2][i])
	}
	fstar := newMultilinearPolynomial(current)
	value := fstar.evaluate(split[3])
	return kzh4Opening{DX: p.aux.DX, DY: dy, DZ: dz, FStar: fstar}, value, nil
}

type pairingLines = [2][len(bls.LoopCounter) - 1]bls.LineEvaluationAff

type preparedVerifier struct {
	srs            *kzh4SRS
	commitments    []kzh4Commitment
	dx             [][]bls.G1Affine
	prefixes       [][]byte
	yLines, zLines []pairingLines
}

// Validate the static DX pairing once against each expected snapshot commitment.
// Every online proof must contain exactly these DX points and this commitment.
func prepareVerifier(srs *kzh4SRS, commitments []kzh4Commitment, dx [][]bls.G1Affine) (*preparedVerifier, error) {
	v := &preparedVerifier{srs: srs, commitments: commitments, dx: dx}
	for t := range commitments {
		if len(dx[t]) != srs.DegreeX {
			return nil, errors.New("invalid snapshot DX length")
		}
		points := append([]bls.G1Affine(nil), dx[t]...)
		var neg bls.G1Affine
		neg.Neg(&commitments[t].C)
		points = append(points, neg)
		qs := append(append([]bls.G2Affine(nil), srs.VX...), srs.V)
		ok, err := bls.PairingCheck(points, qs)
		if err != nil {
			return nil, err
		}
		if !ok {
			return nil, fmt.Errorf("snapshot DX inconsistent with commitment for table %d", t)
		}
		var prefix bytes.Buffer
		prefix.WriteString(artifactMagic)
		if err := writeG1(&prefix, commitments[t].C); err != nil {
			return nil, err
		}
		if err := writeG1Slice(&prefix, dx[t]); err != nil {
			return nil, err
		}
		v.prefixes = append(v.prefixes, prefix.Bytes())
	}
	for _, q := range append(append([]bls.G2Affine(nil), srs.VY...), srs.V) {
		v.yLines = append(v.yLines, bls.PrecomputeLines(q))
	}
	for _, q := range append(append([]bls.G2Affine(nil), srs.VZ...), srs.V) {
		v.zLines = append(v.zLines, bls.PrecomputeLines(q))
	}
	return v, nil
}

func (v *preparedVerifier) verify(t int, point []fr.Element, value fr.Element, c kzh4Commitment, o kzh4Opening) error {
	srs := v.srs
	if !c.C.Equal(&v.commitments[t].C) {
		return errors.New("snapshot commitment mismatch")
	}
	if len(o.DX) != srs.DegreeX || len(o.DY) != srs.DegreeY || len(o.DZ) != srs.DegreeZ || len(o.FStar.evaluations) != srs.DegreeT || o.FStar.numVariables != log2Exact(srs.DegreeT) {
		return errors.New("invalid opening dimensions")
	}
	for i := range o.DX {
		if !o.DX[i].Equal(&v.dx[t][i]) {
			return errors.New("snapshot DX mismatch")
		}
	}
	split, err := splitInput(srs, point)
	if err != nil {
		return err
	}
	check := func(prior, next []bls.G1Affine, r []fr.Element, lines []pairingLines) error {
		c, err := msmSerial(prior, eqEvals(r))
		if err != nil {
			return err
		}
		c.Neg(&c)
		points := append(append([]bls.G1Affine(nil), next...), c)
		// gnark mutates the line evaluations during MillerLoopFixedQ. Keep the
		// precomputed originals immutable across tables and future queries.
		ok, err := bls.PairingCheckFixedQ(points, append([]pairingLines(nil), lines...))
		if err != nil {
			return err
		}
		if !ok {
			return errors.New("KZH pairing check failed")
		}
		return nil
	}
	if err := check(o.DX, o.DY, split[0], v.yLines); err != nil {
		return err
	}
	if err := check(o.DY, o.DZ, split[1], v.zLines); err != nil {
		return err
	}
	lhs, err := msmSerial(srs.HT, o.FStar.evaluations)
	if err != nil {
		return err
	}
	rhs, err := msmSerial(o.DZ, eqEvals(split[2]))
	if err != nil {
		return err
	}
	if !lhs.Equal(&rhs) {
		return errors.New("f_star commitment mismatch")
	}
	actual := o.FStar.evaluate(split[3])
	if !actual.Equal(&value) {
		return errors.New("opening value mismatch")
	}
	return nil
}
