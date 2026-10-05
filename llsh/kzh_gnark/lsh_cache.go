package main

import (
	"bytes"
	"crypto/sha256"
	"encoding/binary"
	"errors"
	"fmt"
	"io"
	"os"
	"path/filepath"

	bls "github.com/consensys/gnark-crypto/ecc/bls12-381"
)

func fileDigest(path string) ([32]byte, error) {
	var out [32]byte
	f, err := os.Open(path)
	if err != nil {
		return out, err
	}
	defer f.Close()
	h := sha256.New()
	if _, err = io.Copy(h, f); err != nil {
		return out, err
	}
	copy(out[:], h.Sum(nil))
	return out, nil
}

func cacheBinding(metadata []byte, srsDigest [32]byte, polyPath string) ([32]byte, error) {
	var out [32]byte
	polyDigest, err := fileDigest(polyPath)
	if err != nil {
		return out, err
	}
	h := sha256.New()
	h.Write([]byte("lsh-kzh4-prepared-v1"))
	h.Write(metadata)
	h.Write(srsDigest[:])
	h.Write(polyDigest[:])
	copy(out[:], h.Sum(nil))
	return out, nil
}

func atomicWrite(path string, data []byte) error {
	f, err := os.CreateTemp(filepath.Dir(path), ".lsh-*")
	if err != nil {
		return err
	}
	tmp := f.Name()
	defer os.Remove(tmp)
	if _, err = f.Write(data); err != nil {
		f.Close()
		return err
	}
	if err = f.Close(); err != nil {
		return err
	}
	return os.Rename(tmp, path)
}

func writeLSHCache(path string, binding [32]byte, c kzh4Commitment, aux kzh4Aux) error {
	var b bytes.Buffer
	b.WriteString("KZHLSHC1")
	b.Write(binding[:])
	if err := writeG1(&b, c.C); err != nil {
		return err
	}
	if err := writeG1SliceRaw(&b, aux.DX); err != nil {
		return err
	}
	if err := writeG1SliceRaw(&b, aux.DXY); err != nil {
		return err
	}
	digest := sha256.Sum256(b.Bytes())
	b.Write(digest[:])
	return atomicWrite(path, b.Bytes())
}

func readLSHCache(path string, binding [32]byte, srs *kzh4SRS) (kzh4Commitment, kzh4Aux, error) {
	var c kzh4Commitment
	var aux kzh4Aux
	b, err := os.ReadFile(path)
	if err != nil {
		return c, aux, err
	}
	expected := 8 + 32 + 48 + 8 + 96*(srs.DegreeX+srs.DegreeX*srs.DegreeY) + 32
	if len(b) != expected || string(b[:8]) != "KZHLSHC1" {
		return c, aux, errors.New("invalid prepared cache size/version")
	}
	digest := sha256.Sum256(b[:len(b)-32])
	if !bytes.Equal(digest[:], b[len(b)-32:]) || !bytes.Equal(b[8:40], binding[:]) {
		return c, aux, errors.New("prepared cache digest mismatch")
	}
	pos := 88
	for _, n := range []int{srs.DegreeX, srs.DegreeX * srs.DegreeY} {
		if binary.BigEndian.Uint32(b[pos:pos+4]) != uint32(n) {
			return c, aux, errors.New("prepared cache dimensions mismatch")
		}
		pos += 4 + 96*n
	}
	r := bytes.NewReader(b[40 : len(b)-32])
	// This is trusted local preprocessing state with stale-state/corruption checks.
	// The cache is not a verifier input; online proofs use strict decoders.
	c.C, err = readG1(r)
	if err != nil {
		return c, aux, err
	}
	aux.DX, err = readG1SliceTrusted(r)
	if err != nil {
		return c, aux, err
	}
	aux.DXY, err = readG1SliceTrusted(r)
	return c, aux, err
}

// Bound all lengths before using the generic artifact decoder on untrusted proofs.
func readLSHArtifact(path string, srs *kzh4SRS) (kzh4Commitment, kzh4Opening, error) {
	var c kzh4Commitment
	var o kzh4Opening
	info, err := os.Stat(path)
	if err != nil {
		return c, o, err
	}
	expected := 8 + 48 + 12 + 48*(srs.DegreeX+srs.DegreeY+srs.DegreeZ) + 16 + 32*srs.DegreeT
	if info.Size() != int64(expected) {
		return c, o, errors.New("invalid artifact size")
	}
	b, err := os.ReadFile(path)
	if err != nil {
		return c, o, err
	}
	if string(b[:8]) != artifactMagic {
		return c, o, errors.New("invalid artifact magic")
	}
	pos := 56
	for _, n := range []int{srs.DegreeX, srs.DegreeY, srs.DegreeZ} {
		if binary.BigEndian.Uint32(b[pos:pos+4]) != uint32(n) {
			return c, o, errors.New("invalid artifact dimensions")
		}
		pos += 4 + 48*n
	}
	if binary.LittleEndian.Uint64(b[pos:pos+8]) != uint64(log2Exact(srs.DegreeT)) || binary.LittleEndian.Uint64(b[pos+8:pos+16]) != uint64(srs.DegreeT) {
		return c, o, errors.New("invalid artifact final polynomial")
	}
	return readArtifact(path)
}

// Compare static C and DX encodings with the validated snapshot, then decode
// only query-dependent points with full subgroup checks.
func (v *preparedVerifier) readOpening(path string, t int) (kzh4Commitment, kzh4Opening, error) {
	var c kzh4Commitment
	var o kzh4Opening
	srs := v.srs
	expected := 8 + 48 + 12 + 48*(srs.DegreeX+srs.DegreeY+srs.DegreeZ) + 16 + 32*srs.DegreeT
	f, err := os.Open(path)
	if err != nil {
		return c, o, err
	}
	defer f.Close()
	b, err := io.ReadAll(io.LimitReader(f, int64(expected)+1))
	if err != nil {
		return c, o, err
	}
	if len(b) != expected {
		return c, o, errors.New("invalid artifact size")
	}
	prefix := v.prefixes[t]
	if !bytes.Equal(b[:len(prefix)], prefix) {
		return c, o, errors.New("snapshot commitment or DX mismatch")
	}
	pos := len(prefix)
	for _, n := range []int{srs.DegreeY, srs.DegreeZ} {
		if binary.BigEndian.Uint32(b[pos:pos+4]) != uint32(n) {
			return c, o, errors.New("invalid artifact dimensions")
		}
		pos += 4 + 48*n
	}
	if binary.LittleEndian.Uint64(b[pos:pos+8]) != uint64(log2Exact(srs.DegreeT)) || binary.LittleEndian.Uint64(b[pos+8:pos+16]) != uint64(srs.DegreeT) {
		return c, o, errors.New("invalid artifact final polynomial")
	}
	r := bytes.NewReader(b[len(prefix):])
	c = v.commitments[t]
	o.DX = v.dx[t]
	o.DY, err = readG1Slice(r)
	if err != nil {
		return c, o, err
	}
	o.DZ, err = readG1Slice(r)
	if err != nil {
		return c, o, err
	}
	n, err := readU64(r)
	if err != nil {
		return c, o, err
	}
	o.FStar.numVariables = int(n)
	o.FStar.evaluations, err = readFrBigEndianSlice(r)
	if err == nil && r.Len() != 0 {
		err = errors.New("trailing artifact data")
	}
	return c, o, err
}

func snapshotArtifact(snapshot string, t int) string {
	return filepath.Join(snapshot, "commitments", fmt.Sprintf("C_L_%d.artifact", t))
}
func snapshotPoly(snapshot string, t int) string {
	return filepath.Join(snapshot, "prover_state", fmt.Sprintf("poly_%d.bin", t))
}
func snapshotCache(snapshot string, t int) string {
	return filepath.Join(snapshot, "prover_state", fmt.Sprintf("kzh_%d.cache", t))
}
func queryArtifact(t int) string {
	return filepath.Join("openings", fmt.Sprintf("C_L_%d.query.artifact", t))
}

func sameDX(a, b []bls.G1Affine) bool {
	if len(a) != len(b) {
		return false
	}
	for i := range a {
		if !a[i].Equal(&b[i]) {
			return false
		}
	}
	return true
}
