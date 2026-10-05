package main

// Compact query artifacts omit C and DX, which belong to the authenticated
// snapshot. DY, DZ and FStar remain query-dependent and are checked normally.
import (
	"bytes"
	"encoding/binary"
	"errors"
	"io"
	"os"
)

const latticeCompactVersion = "lattice-weighted-kzh4-compact-v2"
const latticeCompactMagic = "LKZHC002"

func writeLatticeCompact(path string, opening kzh4Opening) error {
	var b bytes.Buffer
	b.WriteString(latticeCompactMagic)
	if err := writeG1Slice(&b, opening.DY); err != nil {
		return err
	}
	if err := writeG1Slice(&b, opening.DZ); err != nil {
		return err
	}
	if err := writeU64(&b, uint64(opening.FStar.numVariables)); err != nil {
		return err
	}
	if err := writeFrBigEndianSlice(&b, opening.FStar.evaluations); err != nil {
		return err
	}
	return os.WriteFile(path, b.Bytes(), 0644)
}

func (v *preparedVerifier) readLatticeCompact(path string, table int) (kzh4Commitment, kzh4Opening, error) {
	var c kzh4Commitment
	var o kzh4Opening
	if table < 0 || table >= len(v.commitments) {
		return c, o, errors.New("invalid compact table ID")
	}
	srs := v.srs
	expected := 8 + 8 + 48*(srs.DegreeY+srs.DegreeZ) + 16 + 32*srs.DegreeT
	f, err := os.Open(path)
	if err != nil {
		return c, o, err
	}
	defer f.Close()
	b, err := io.ReadAll(io.LimitReader(f, int64(expected)+1))
	if err != nil {
		return c, o, err
	}
	if len(b) != expected || string(b[:8]) != latticeCompactMagic {
		return c, o, errors.New("invalid compact artifact size or magic")
	}
	// Check lengths before the generic decoders allocate from untrusted input.
	pos := 8
	for _, n := range []int{srs.DegreeY, srs.DegreeZ} {
		if binary.BigEndian.Uint32(b[pos:pos+4]) != uint32(n) {
			return c, o, errors.New("invalid compact artifact dimensions")
		}
		pos += 4 + 48*n
	}
	if binary.LittleEndian.Uint64(b[pos:pos+8]) != uint64(log2Exact(srs.DegreeT)) || binary.LittleEndian.Uint64(b[pos+8:pos+16]) != uint64(srs.DegreeT) {
		return c, o, errors.New("invalid compact final polynomial")
	}
	// Decode each point vector in its own bounded slice. The generic curve
	// decoder also supports uncompressed points; those must not consume bytes
	// from a later component and turn them into an unchecked allocation length.
	dyEnd := 8 + 4 + 48*srs.DegreeY
	r := bytes.NewReader(b[8:dyEnd])
	// Only the snapshot supplies static commitments. prepareVerifier has checked
	// their pairing relation, and the envelope must match its full snapshot ID.
	c, o.DX = v.commitments[table], v.dx[table]
	if o.DY, err = readG1Slice(r); err != nil {
		return c, o, err
	}
	if r.Len() != 0 {
		return c, o, errors.New("trailing compact DY data")
	}
	r.Reset(b[dyEnd:pos])
	if o.DZ, err = readG1Slice(r); err != nil {
		return c, o, err
	}
	if r.Len() != 0 {
		return c, o, errors.New("trailing compact DZ data")
	}
	r.Reset(b[pos:])
	numVars, err := readU64(r)
	if err != nil {
		return c, o, err
	}
	o.FStar.numVariables = int(numVars)
	if o.FStar.evaluations, err = readFrBigEndianSlice(r); err != nil {
		return c, o, err
	}
	if r.Len() != 0 {
		return c, o, errors.New("trailing compact artifact data")
	}
	return c, o, nil
}
