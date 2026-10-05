package main

import (
	"bufio"
	"bytes"
	"crypto/sha256"
	"encoding/binary"
	"encoding/json"
	"errors"
	"flag"
	"fmt"
	"io"
	"math/bits"
	"os"
	"path/filepath"
	"runtime"
	"runtime/debug"
	"sort"
	"sync/atomic"
	"time"

	bls "github.com/consensys/gnark-crypto/ecc/bls12-381"
	"github.com/consensys/gnark-crypto/ecc/bls12-381/fr"
)

type latticeMetadata struct {
	Version           string `json:"protocol_version"`
	N                 int    `json:"database_rows"`
	PaddedLength      int    `json:"padded_coefficients"`
	ProfileDigest     string `json:"profile_sha256"`
	ProjectionsDigest string `json:"projections_binary_sha256"`
	DatabaseDigest    string `json:"database_int16_sha256"`
	SRSDigest         string `json:"srs_sha256"`
}
type latticeEntry struct {
	Table      int    `json:"table_id"`
	Label      string `json:"query_label"`
	Evaluation string `json:"polynomial_evaluation"`
	Value      string `json:"opening_value"`
}
type latticeProof struct {
	Version  string         `json:"proof_kind"`
	Snapshot string         `json:"snapshot_id"`
	Query    string         `json:"query_digest"`
	Entries  []latticeEntry `json:"openings"`
}
type latticeServer struct {
	hasher     *latticeHasher
	metadata   latticeMetadata
	srs        *kzh4SRS
	snapshotID string
	polys      []*preparedPolynomial
	indexes    [][]latticeKey
	verifier   *preparedVerifier
	workers    int
}

func digestString(path string) (string, error) {
	d, e := fileDigest(path)
	return fmt.Sprintf("%x", d), e
}
func queryDigest(q []int16) string {
	raw := make([]byte, 256)
	for i, v := range q {
		binary.LittleEndian.PutUint16(raw[2*i:], uint16(v))
	}
	h := sha256.New()
	h.Write([]byte(latticeVersion + "/query"))
	h.Write(raw)
	return fmt.Sprintf("%x", h.Sum(nil))
}
func commandLattice(command string, args []string) error {
	flags := flag.NewFlagSet(command, flag.ContinueOnError)
	snapshot := flags.String("snapshot", "", "trusted snapshot")
	srs := flags.String("srs", "", "KZH SRS")
	profile := flags.String("profile", "", "expected frozen classifier profile")
	projections := flags.String("projections", "", "binary projection manifest")
	database := flags.String("database", "", "raw little-endian signed-int16 database")
	mode := flags.String("mode", "prover", "prover or verifier")
	workers := flags.Int("workers", runtime.GOMAXPROCS(0), "parallel tables")
	if err := flags.Parse(args); err != nil {
		return err
	}
	if *workers < 1 || *workers > 64 {
		return errors.New("workers must be 1..64")
	}
	if *profile == "" {
		return errors.New("expected --profile is required")
	}
	if command == "lattice-labels" {
		h, err := readLatticeHasher(*profile, *projections)
		if err != nil {
			return err
		}
		return serveLattice(&latticeServer{hasher: h, workers: *workers}, "labels", time.Now())
	}
	if *snapshot == "" || *srs == "" {
		return errors.New("--snapshot and --srs required")
	}
	if command == "lattice-setup" {
		return setupLattice(*snapshot, *srs, *profile, *projections, *database, *workers)
	}
	start := time.Now()
	server, err := loadLatticeServer(*snapshot, *srs, *profile, *mode, *workers)
	if err != nil {
		return err
	}
	return serveLattice(server, *mode, start)
}

func setupLattice(snapshot, srsPath, profilePath, projectionsPath, databasePath string, workers int) error {
	start := time.Now()
	if _, err := os.Stat(snapshot); !os.IsNotExist(err) {
		return errors.New("setup requires a new snapshot directory")
	}
	h, err := readLatticeHasher(profilePath, projectionsPath)
	if err != nil {
		return err
	}
	if err = os.MkdirAll(filepath.Dir(snapshot), 0755); err != nil {
		return err
	}
	stage, err := os.MkdirTemp(filepath.Dir(snapshot), ".lattice-setup-")
	if err != nil {
		return err
	}
	defer os.RemoveAll(stage)
	for _, sub := range []string{"commitments", "prover_state"} {
		if err = os.MkdirAll(filepath.Join(stage, sub), 0755); err != nil {
			return err
		}
	}
	for _, pair := range [][2]string{{profilePath, "profile.json"}, {projectionsPath, "projections.bin"}} {
		raw, err := os.ReadFile(pair[0])
		if err != nil {
			return err
		}
		if err = atomicWrite(filepath.Join(stage, pair[1]), raw); err != nil {
			return err
		}
	}
	padded := 1 << bits.Len(uint(h.Profile.N))
	tick := time.Now()
	var srs *kzh4SRS
	if _, err = os.Stat(srsPath); os.IsNotExist(err) {
		srs, err = setup(log2Exact(padded))
		if err != nil {
			return err
		}
		if err = os.MkdirAll(filepath.Dir(srsPath), 0755); err != nil {
			return err
		}
		if err = writeSRS(srsPath, srs); err != nil {
			return err
		}
	} else {
		srs, err = readSRS(srsPath, true)
		if err != nil {
			return err
		}
	}
	if srs.DegreeX*srs.DegreeY*srs.DegreeZ*srs.DegreeT != padded {
		return errors.New("SRS dimension mismatch")
	}
	srsSeconds := time.Since(tick).Seconds()
	srsDigest, err := fileDigest(srsPath)
	if err != nil {
		return err
	}
	meta := latticeMetadata{Version: latticeVersion, N: h.Profile.N, PaddedLength: padded, SRSDigest: fmt.Sprintf("%x", srsDigest)}
	if meta.ProfileDigest, err = digestString(profilePath); err != nil {
		return err
	}
	if meta.ProjectionsDigest, err = digestString(projectionsPath); err != nil {
		return err
	}
	if meta.DatabaseDigest, err = digestString(databasePath); err != nil {
		return err
	}
	if err = writeJSON(filepath.Join(stage, "metadata.json"), meta); err != nil {
		return err
	}
	metadata, err := os.ReadFile(filepath.Join(stage, "metadata.json"))
	if err != nil {
		return err
	}
	raw, err := os.ReadFile(databasePath)
	if err != nil {
		return err
	}
	if len(raw) != meta.N*128*2 {
		return errors.New("database size mismatch")
	}
	db := make([]int16, meta.N*128)
	for i := range db {
		db[i] = int16(binary.LittleEndian.Uint16(raw[2*i:]))
		if db[i] < -128 || db[i] > 127 {
			return errors.New("database out of declared range")
		}
	}
	raw = nil
	tableTimes := make([]map[string]float64, h.Profile.Tables)
	var completed atomic.Int64
	err = parallelTables(h.Profile.Tables, workers, func(t int) error {
		tick := time.Now()
		roots := make([]fr.Element, meta.N)
		keys := make([]latticeKey, meta.N)
		for i := range roots {
			var err error
			keys[i], err = h.label(t, db[i*128:(i+1)*128])
			if err != nil {
				return err
			}
			roots[i], err = keys[i].scalar()
			if err != nil {
				return err
			}
		}
		hashing := time.Since(tick).Seconds()
		tick = time.Now()
		if err := writeLatticeIndex(latticeIndexPath(stage, t), keys); err != nil {
			return err
		}
		indexing := time.Since(tick).Seconds()
		tick = time.Now()
		coeff := characteristicPolynomial(roots)
		coeff = append(coeff, make([]fr.Element, padded-len(coeff))...)
		polynomial := time.Since(tick).Seconds()
		tick = time.Now()
		poly := multilinearPolynomial{numVariables: log2Exact(padded), evaluations: coeff}
		c, aux, err := commit(srs, poly)
		if err != nil {
			return err
		}
		if err = writeCxxScalarVector(snapshotPoly(stage, t), coeff); err != nil {
			return err
		}
		binding, err := cacheBinding(metadata, srsDigest, snapshotPoly(stage, t))
		if err != nil {
			return err
		}
		if err = writeLSHCache(snapshotCache(stage, t), binding, c, aux); err != nil {
			return err
		}
		point := make([]fr.Element, poly.numVariables)
		opening, err := open(srs, point, aux, poly)
		if err != nil {
			return err
		}
		if err = verify(srs, point, &coeff[0], c, opening); err != nil {
			return err
		}
		if err = writeArtifact(snapshotArtifact(stage, t), c, opening); err != nil {
			return err
		}
		tableTimes[t] = map[string]float64{"hash_sec": hashing, "index_sec": indexing, "polynomial_sec": polynomial, "commit_cache_artifact_sec": time.Since(tick).Seconds()}
		n := completed.Add(1)
		if n%16 == 0 {
			fmt.Fprintf(os.Stderr, "%s preprocessing: %d/%d tables committed (%.1fs)\n", h.Profile.Method, n, h.Profile.Tables, time.Since(start).Seconds())
		}
		return nil
	})
	if err != nil {
		return err
	}
	metrics := map[string]any{"method": h.Profile.Method, "preprocessing_sec": time.Since(start).Seconds(), "srs_setup_or_load_sec": srsSeconds, "tables": h.Profile.Tables, "table_metrics": tableTimes, "N": meta.N, "padded_coefficients": padded, "workers": workers, "peak_rss_bytes": peakRSSBytes(), "root_multiplicities_preserved": true}
	if err = writeJSON(filepath.Join(stage, "preprocessing_metrics.json"), metrics); err != nil {
		return err
	}
	if err = os.Rename(stage, snapshot); err != nil {
		return err
	}
	return json.NewEncoder(os.Stdout).Encode(metrics)
}

func loadLatticeServer(snapshot, srsPath, expectedProfile, mode string, workers int) (*latticeServer, error) {
	if mode != "prover" && mode != "verifier" {
		return nil, errors.New("invalid mode")
	}
	metadata, err := os.ReadFile(filepath.Join(snapshot, "metadata.json"))
	if err != nil {
		return nil, err
	}
	var meta latticeMetadata
	if err = json.Unmarshal(metadata, &meta); err != nil {
		return nil, err
	}
	if meta.Version != latticeVersion {
		return nil, errors.New("snapshot protocol mismatch")
	}
	for _, pair := range [][2]string{{expectedProfile, meta.ProfileDigest}, {filepath.Join(snapshot, "profile.json"), meta.ProfileDigest}, {filepath.Join(snapshot, "projections.bin"), meta.ProjectionsDigest}, {srsPath, meta.SRSDigest}} {
		digest, err := digestString(pair[0])
		if err != nil {
			return nil, err
		}
		if digest != pair[1] {
			return nil, errors.New("snapshot/profile/projection/SRS digest mismatch")
		}
	}
	h, err := readLatticeHasher(filepath.Join(snapshot, "profile.json"), filepath.Join(snapshot, "projections.bin"))
	if err != nil {
		return nil, err
	}
	if meta.N != h.Profile.N || meta.PaddedLength != 1<<bits.Len(uint(meta.N)) {
		return nil, errors.New("snapshot dimension mismatch")
	}
	srs, err := readVerifierSRS(srsPath)
	if err != nil {
		return nil, err
	}
	if srs.DegreeX*srs.DegreeY*srs.DegreeZ*srs.DegreeT != meta.PaddedLength {
		return nil, errors.New("SRS dimension mismatch")
	}
	s := &latticeServer{hasher: h, metadata: meta, srs: srs, workers: workers}
	n := h.Profile.Tables
	cs := make([]kzh4Commitment, n)
	dx := make([][]bls.G1Affine, n)
	digest := sha256.New()
	digest.Write([]byte(latticeVersion))
	digest.Write(metadata)
	for t := 0; t < n; t++ {
		c, o, err := readLSHArtifact(snapshotArtifact(snapshot, t), srs)
		if err != nil {
			return nil, err
		}
		cs[t], dx[t] = c, o.DX
		hash, err := fileDigest(snapshotArtifact(snapshot, t))
		if err != nil {
			return nil, err
		}
		digest.Write(hash[:])
	}
	s.snapshotID = fmt.Sprintf("%x", digest.Sum(nil))
	if mode == "verifier" {
		s.verifier, err = prepareVerifier(srs, cs, dx)
		if err != nil {
			return nil, err
		}
	} else {
		s.polys = make([]*preparedPolynomial, n)
		s.indexes = make([][]latticeKey, n)
		srsDigest, err := fileDigest(srsPath)
		if err != nil {
			return nil, err
		}
		err = parallelTables(n, workers, func(t int) error {
			binding, err := cacheBinding(metadata, srsDigest, snapshotPoly(snapshot, t))
			if err != nil {
				return err
			}
			c, aux, err := readLSHCache(snapshotCache(snapshot, t), binding, srs)
			if err != nil {
				return err
			}
			if !c.C.Equal(&cs[t].C) || !sameDX(aux.DX, dx[t]) {
				return errors.New("cached state differs from snapshot")
			}
			coeff, err := readScalarVectorCxx(snapshotPoly(snapshot, t))
			if err != nil {
				return err
			}
			s.polys[t], err = preparePolynomial(srs, multilinearPolynomial{numVariables: log2Exact(meta.PaddedLength), evaluations: coeff}, c, aux)
			if err != nil {
				return err
			}
			s.indexes[t], err = readLatticeIndex(latticeIndexPath(snapshot, t), meta.N)
			return err
		})
		if err != nil {
			return nil, err
		}
	}
	return s, nil
}

func (s *latticeServer) labels(q []int16) ([]latticeKey, error) {
	labels := make([]latticeKey, s.hasher.Profile.Tables)
	err := parallelTables(len(labels), s.workers, func(t int) error { var err error; labels[t], err = s.hasher.label(t, q); return err })
	return labels, err
}
func (s *latticeServer) classify(labels []latticeKey) ([]int, int, []bool) {
	empty := make([]bool, len(labels))
	for t, k := range labels {
		index := s.indexes[t]
		i := sort.Search(len(index), func(i int) bool { return !index[i].less(k) })
		empty[t] = i == len(index) || index[i] != k
	}
	selected, score := selectedLatticeTables(s.hasher, empty)
	return selected, score, empty
}

func serveLattice(s *latticeServer, mode string, start time.Time) error {
	debug.FreeOSMemory()
	encoder := json.NewEncoder(os.Stdout)
	if err := encoder.Encode(map[string]any{"ready": true, "method": s.hasher.Profile.Method, "mode": mode, "snapshot_id": s.snapshotID, "initialization_sec": time.Since(start).Seconds(), "peak_rss_bytes": peakRSSBytes(), "workers": s.workers}); err != nil {
		return err
	}
	scanner := bufio.NewScanner(os.Stdin)
	scanner.Buffer(make([]byte, 65536), 1<<20)
	for scanner.Scan() {
		tick := time.Now()
		var req lshRequest
		var q []int16
		result := map[string]any{}
		err := json.Unmarshal(scanner.Bytes(), &req)
		if err == nil {
			q, err = latticeQuery(req.Query)
		}
		if err == nil {
			switch req.Op {
			case "labels", "classify":
				var labels []latticeKey
				labels, err = s.labels(q)
				if err == nil {
					names := make([]string, len(labels))
					for i, k := range labels {
						v, e := k.scalar()
						if e != nil {
							err = e
							break
						}
						names[i] = v.String()
					}
					result["labels"] = names
					if req.Op == "classify" {
						if mode != "prover" {
							err = errors.New("classification needs prover index")
						} else {
							selected, score, empty := s.classify(labels)
							result["classifier_accepted"] = selected != nil
							result["weighted_empty_score"] = score
							result["empty_by_table"] = empty
							result["selected_tables"] = selected
							result["opening_count"] = len(selected)
						}
					}
				}
			case "prove":
				if mode != "prover" {
					err = errors.New("not a prover")
				} else {
					result, err = s.proveLattice(req, q)
				}
			case "verify":
				if mode != "verifier" {
					err = errors.New("not a verifier")
				} else {
					result, err = s.verifyLattice(req, q)
				}
			default:
				err = errors.New("unknown operation")
			}
		}
		if result == nil {
			result = map[string]any{}
		}
		result["ok"] = err == nil
		result["id"] = req.ID
		result["response_sec"] = time.Since(tick).Seconds()
		result["peak_rss_bytes"] = peakRSSBytes()
		if err != nil {
			result["error"] = err.Error()
		}
		if err = encoder.Encode(result); err != nil {
			return err
		}
	}
	return scanner.Err()
}

func (s *latticeServer) proveLattice(req lshRequest, q []int16) (map[string]any, error) {
	if req.Proof == "" {
		return nil, errors.New("proof path required")
	}
	start := time.Now()
	labels, err := s.labels(q)
	if err != nil {
		return nil, err
	}
	selected, score, _ := s.classify(labels)
	classifySeconds := time.Since(start).Seconds()
	if selected == nil {
		// Replace the requested envelope with an explicit rejection, so a previous
		// successful certificate at this path cannot be mistaken for a new result.
		if err = os.MkdirAll(filepath.Dir(req.Proof), 0755); err != nil {
			return nil, err
		}
		if err = writeJSON(req.Proof, map[string]any{"proof_kind": "not_proven_far", "snapshot_id": s.snapshotID, "query_digest": queryDigest(q)}); err != nil {
			return nil, err
		}
		return map[string]any{"classifier_accepted": false, "opening_count": 0, "weighted_empty_score": score, "classification_sec": classifySeconds, "proof_size_bytes": 0}, nil
	}
	proof := latticeProof{Version: latticeCompactVersion, Snapshot: s.snapshotID, Query: queryDigest(q), Entries: make([]latticeEntry, len(selected))}
	openings := make([]kzh4Opening, len(selected))
	tick := time.Now()
	err = parallelTables(len(selected), s.workers, func(i int) error {
		t := selected[i]
		label, err := labels[t].scalar()
		if err != nil {
			return err
		}
		point, denominator, err := univariatePoint(label, log2Exact(s.metadata.PaddedLength))
		if err != nil {
			return err
		}
		o, value, err := s.polys[t].openPrepared(s.srs, point)
		if err != nil {
			return err
		}
		var evaluation fr.Element
		evaluation.Mul(&value, &denominator)
		if evaluation.IsZero() {
			return errors.New("index selected a nonempty polynomial bucket")
		}
		proof.Entries[i] = latticeEntry{Table: t, Label: label.String(), Evaluation: evaluation.String(), Value: value.String()}
		openings[i] = o
		return nil
	})
	if err != nil {
		return nil, err
	}
	openingSeconds := time.Since(tick).Seconds()
	tick = time.Now()
	if err = os.MkdirAll(filepath.Join(filepath.Dir(req.Proof), "openings"), 0755); err != nil {
		return nil, err
	}
	var size int64
	weight := 0
	for i, t := range selected {
		path := filepath.Join(filepath.Dir(req.Proof), queryArtifact(t))
		if err = writeLatticeCompact(path, openings[i]); err != nil {
			return nil, err
		}
		stat, err := os.Stat(path)
		if err != nil {
			return nil, err
		}
		size += stat.Size()
		weight += s.hasher.Tables[t].Weight
	}
	if err = writeJSON(req.Proof, proof); err != nil {
		return nil, err
	}
	stat, err := os.Stat(req.Proof)
	if err != nil {
		return nil, err
	}
	size += stat.Size()
	return map[string]any{"classifier_accepted": true, "weighted_empty_score": score, "certified_weight": weight, "opening_count": len(selected), "classification_sec": classifySeconds, "opening_sec": openingSeconds, "serialization_sec": time.Since(tick).Seconds(), "compute_sec": classifySeconds + openingSeconds, "proof_size_bytes": size, "selected_tables": selected}, nil
}

func (s *latticeServer) verifyLattice(req lshRequest, q []int16) (map[string]any, error) {
	file, err := os.Open(req.Proof)
	if err != nil {
		return nil, err
	}
	defer file.Close()
	raw, err := io.ReadAll(io.LimitReader(file, (1<<20)+1))
	if err != nil {
		return nil, err
	}
	if len(raw) > 1<<20 {
		return nil, errors.New("oversized proof envelope")
	}
	decoder := json.NewDecoder(bytes.NewReader(raw))
	decoder.DisallowUnknownFields()
	var p latticeProof
	if err = decoder.Decode(&p); err != nil {
		return nil, err
	}
	if decoder.Decode(new(any)) != io.EOF {
		return nil, errors.New("trailing JSON")
	}
	if (p.Version != latticeVersion && p.Version != latticeCompactVersion) || p.Snapshot != s.snapshotID || p.Query != queryDigest(q) || len(p.Entries) < 1 || len(p.Entries) > s.hasher.Profile.Tables {
		return nil, errors.New("wrong proof version/snapshot/query or opening count")
	}
	weight := 0
	last := -1
	for _, entry := range p.Entries {
		if entry.Table <= last || entry.Table >= s.hasher.Profile.Tables {
			return nil, errors.New("duplicate, unordered or invalid table ID")
		}
		last = entry.Table
		weight += s.hasher.Tables[entry.Table].Weight
	}
	if weight < s.hasher.Profile.Threshold {
		return nil, errors.New("insufficient certified weight")
	}
	err = parallelTables(len(p.Entries), s.workers, func(i int) error {
		entry := p.Entries[i]
		t := entry.Table
		key, err := s.hasher.label(t, q)
		if err != nil {
			return err
		}
		label, err := key.scalar()
		if err != nil {
			return err
		}
		if label.String() != entry.Label {
			return errors.New("query label mismatch")
		}
		evaluation, err := canonicalScalar(entry.Evaluation)
		if err != nil {
			return err
		}
		if evaluation.IsZero() {
			return errors.New("zero polynomial evaluation")
		}
		value, err := canonicalScalar(entry.Value)
		if err != nil {
			return err
		}
		point, denominator, err := univariatePoint(label, log2Exact(s.metadata.PaddedLength))
		if err != nil {
			return err
		}
		var expected fr.Element
		expected.Mul(&value, &denominator)
		if !expected.Equal(&evaluation) {
			return errors.New("univariate evaluation mismatch")
		}
		path := filepath.Join(filepath.Dir(req.Proof), queryArtifact(t))
		var c kzh4Commitment
		var o kzh4Opening
		if p.Version == latticeCompactVersion {
			c, o, err = s.verifier.readLatticeCompact(path, t)
		} else {
			// Explicit legacy version preserves verification of saved certificates.
			c, o, err = s.verifier.readOpening(path, t)
		}
		if err != nil {
			return err
		}
		return s.verifier.verify(t, point, value, c, o)
	})
	if err != nil {
		return nil, err
	}
	return map[string]any{"valid": true, "opening_count": len(p.Entries), "certified_weight": weight}, nil
}
