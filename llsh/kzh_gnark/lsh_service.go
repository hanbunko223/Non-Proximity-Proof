package main

import (
	"bufio"
	"encoding/json"
	"errors"
	"flag"
	"fmt"
	"os"
	"path/filepath"
	"runtime"
	"runtime/debug"
	"runtime/pprof"
	"sync"
	"syscall"
	"time"

	bls "github.com/consensys/gnark-crypto/ecc/bls12-381"
	"github.com/consensys/gnark-crypto/ecc/bls12-381/fr"
)

func parallelTables(n, workers int, fn func(int) error) error {
	if workers < 1 {
		workers = 1
	}
	if workers > n {
		workers = n
	}
	jobs := make(chan int, n)
	errs := make([]error, n)
	for t := 0; t < n; t++ {
		jobs <- t
	}
	close(jobs)
	var wg sync.WaitGroup
	for w := 0; w < workers; w++ {
		wg.Add(1)
		go func() {
			defer wg.Done()
			for t := range jobs {
				errs[t] = fn(t)
			}
		}()
	}
	wg.Wait()
	for t, err := range errs {
		if err != nil {
			return fmt.Errorf("table %d: %w", t, err)
		}
	}
	return nil
}

func peakRSSBytes() int64 {
	var u syscall.Rusage
	if syscall.Getrusage(syscall.RUSAGE_SELF, &u) != nil {
		return 0
	}
	if runtime.GOOS == "darwin" {
		return u.Maxrss
	}
	return u.Maxrss * 1024
}

func writeJSON(path string, v any) error {
	b, err := json.MarshalIndent(v, "", "  ")
	if err != nil {
		return err
	}
	return atomicWrite(path, append(b, '\n'))
}

func commandLSH(command string, args []string) error {
	flags := flag.NewFlagSet(command, flag.ContinueOnError)
	snapshot := flags.String("snapshot", "", "trusted snapshot directory")
	srsPath := flags.String("srs", "", "trusted SRS path")
	database := flags.String("database", "", "centered integer SIFT database")
	mode := flags.String("mode", "prover", "prover or verifier")
	workers := flags.Int("workers", runtime.GOMAXPROCS(0), "parallel tables")
	n := flags.Int("n", 100000, "database vector count")
	dimension := flags.Int("dimension", 128, "vector dimension")
	tables := flags.Int("tables", 16, "LSH tables")
	hashes := flags.Int("hashes", 16, "hashes per table")
	width := flags.Int64("width", 32768, "bucket width")
	seed := flags.Uint64("seed", 7, "projection seed")
	if err := flags.Parse(args); err != nil {
		return err
	}
	if *snapshot == "" || *srsPath == "" {
		return errors.New("--snapshot and --srs are required")
	}
	if *workers < 1 || *workers > 64 {
		return errors.New("workers must be in 1..64")
	}
	switch command {
	case "lsh-setup":
		if *database == "" {
			return errors.New("--database is required")
		}
		p := lshProfile{Version: "lsh-farness-v1", Family: "integer_uniform", N: *n, Dimension: *dimension, Tables: *tables, Hashes: *hashes, Width: *width, Seed: *seed, CoordBits: 8, ProjectionBits: 8}
		if err := p.fillBounds(); err != nil {
			return err
		}
		return setupLSH(*snapshot, *srsPath, *database, p, *workers)
	case "lsh-prepare":
		return prepareLSHCache(*snapshot, *srsPath, *workers)
	case "lsh-serve":
		return serveLSH(*snapshot, *srsPath, *mode, *workers)
	}
	return errors.New("unknown LSH command")
}

func setupLSH(snapshot, srsPath, database string, p lshProfile, workers int) error {
	start := time.Now()
	if _, err := os.Stat(snapshot); !os.IsNotExist(err) {
		return errors.New("setup requires a new snapshot directory")
	}
	if err := os.MkdirAll(filepath.Dir(snapshot), 0755); err != nil {
		return err
	}
	staging, err := os.MkdirTemp(filepath.Dir(snapshot), ".lsh-setup-")
	if err != nil {
		return err
	}
	defer os.RemoveAll(staging)
	for _, sub := range []string{"commitments", "prover_state"} {
		if err := os.MkdirAll(filepath.Join(staging, sub), 0755); err != nil {
			return err
		}
	}
	srsStart := time.Now()
	var srs *kzh4SRS
	if _, err := os.Stat(srsPath); os.IsNotExist(err) {
		srs, err = setup(log2Exact(p.PaddedLength))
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
	if srs.DegreeX*srs.DegreeY*srs.DegreeZ*srs.DegreeT != p.PaddedLength {
		return errors.New("SRS dimensions mismatch")
	}
	srsSeconds := time.Since(srsStart).Seconds()
	if err := writeJSON(filepath.Join(staging, "metadata.json"), p); err != nil {
		return err
	}
	metadata, err := os.ReadFile(filepath.Join(staging, "metadata.json"))
	if err != nil {
		return err
	}
	srsDigest, err := fileDigest(srsPath)
	if err != nil {
		return err
	}
	dbStart := time.Now()
	db, err := readLSHDatabase(database, p)
	if err != nil {
		return err
	}
	dbDigest, err := fileDigest(database)
	if err != nil {
		return err
	}
	if err := writeJSON(filepath.Join(staging, "input_manifest.json"), map[string]any{"dataset_name": "sift_100k_1k_centered", "database_file": database, "database_sha256": fmt.Sprintf("%x", dbDigest)}); err != nil {
		return err
	}
	readSeconds := time.Since(dbStart).Seconds()
	proj := makeLSHProjections(p)
	tableTimes := make([]map[string]float64, p.Tables)
	err = parallelTables(p.Tables, workers, func(t int) error {
		timer := time.Now()
		roots := make([]fr.Element, p.N)
		row := make([]int64, p.Dimension)
		for i := 0; i < p.N; i++ {
			for d := range row {
				row[d] = int64(db[i*p.Dimension+d])
			}
			roots[i] = lshLabel(p, proj[t], row)
		}
		labelSeconds := time.Since(timer).Seconds()
		timer = time.Now()
		coeff := characteristicPolynomial(roots)
		coeff = append(coeff, make([]fr.Element, p.PaddedLength-len(coeff))...)
		polySeconds := time.Since(timer).Seconds()
		timer = time.Now()
		poly := multilinearPolynomial{numVariables: log2Exact(p.PaddedLength), evaluations: coeff}
		c, aux, err := commit(srs, poly)
		if err != nil {
			return err
		}
		commitSeconds := time.Since(timer).Seconds()
		if err := writeCxxScalarVector(snapshotPoly(staging, t), coeff); err != nil {
			return err
		}
		binding, err := cacheBinding(metadata, srsDigest, snapshotPoly(staging, t))
		if err != nil {
			return err
		}
		if err := writeLSHCache(snapshotCache(staging, t), binding, c, aux); err != nil {
			return err
		}
		// The setup artifact uses the same standard KZH4 format as the old setup.
		point := make([]fr.Element, poly.numVariables)
		o, err := open(srs, point, aux, poly)
		if err != nil {
			return err
		}
		if err := verify(srs, point, &coeff[0], c, o); err != nil {
			return err
		}
		if err := writeArtifact(snapshotArtifact(staging, t), c, o); err != nil {
			return err
		}
		tableTimes[t] = map[string]float64{"labels_sec": labelSeconds, "polynomial_sec": polySeconds, "commit_aux_sec": commitSeconds}
		return nil
	})
	if err != nil {
		return err
	}
	metrics := map[string]any{"phase": "database_preprocessing", "preprocessing_sec": time.Since(start).Seconds(), "srs_setup_or_load_sec": srsSeconds, "database_read_hash_sec": readSeconds, "tables": tableTimes, "N": p.N, "workers": workers, "peak_rss_bytes": peakRSSBytes()}
	if err := writeJSON(filepath.Join(staging, "preprocessing_metrics.json"), metrics); err != nil {
		return err
	}
	if err := os.Rename(staging, snapshot); err != nil {
		return err
	}
	return json.NewEncoder(os.Stdout).Encode(metrics)
}

func prepareLSHCache(snapshot, srsPath string, workers int) error {
	start := time.Now()
	p, metadata, err := readLSHProfile(snapshot)
	if err != nil {
		return err
	}
	srs, err := readSRS(srsPath, true)
	if err != nil {
		return err
	}
	digest, err := fileDigest(srsPath)
	if err != nil {
		return err
	}
	err = parallelTables(p.Tables, workers, func(t int) error {
		coeff, err := readScalarVectorCxx(snapshotPoly(snapshot, t))
		if err != nil {
			return err
		}
		if len(coeff) != p.PaddedLength {
			return errors.New("coefficient length mismatch")
		}
		c, aux, err := commit(srs, newMultilinearPolynomial(coeff))
		if err != nil {
			return err
		}
		expected, _, err := readLSHArtifact(snapshotArtifact(snapshot, t), srs)
		if err != nil {
			return err
		}
		if !c.C.Equal(&expected.C) {
			return errors.New("polynomial does not match snapshot commitment")
		}
		binding, err := cacheBinding(metadata, digest, snapshotPoly(snapshot, t))
		if err != nil {
			return err
		}
		return writeLSHCache(snapshotCache(snapshot, t), binding, c, aux)
	})
	if err != nil {
		return err
	}
	return json.NewEncoder(os.Stdout).Encode(map[string]any{"phase": "cache_preprocessing", "preprocessing_sec": time.Since(start).Seconds(), "peak_rss_bytes": peakRSSBytes()})
}

type lshProof struct {
	Kind      string   `json:"proof_kind"`
	Labels    []string `json:"query_labels"`
	Values    []string `json:"evaluation_values"`
	Openings  []string `json:"opening_values"`
	Nonzero   bool     `json:"all_polynomial_evaluations_nonzero"`
	Artifacts []string `json:"opening_artifacts"`
}

type lshRequest struct {
	Op    string  `json:"op"`
	Query []int64 `json:"query"`
	Proof string  `json:"proof"`
	ID    any     `json:"id"`
}

type lshServer struct {
	profile  lshProfile
	srs      *kzh4SRS
	proj     [][]lshProjection
	polys    []*preparedPolynomial
	verifier *preparedVerifier
	workers  int
}

func loadLSHServer(snapshot, srsPath, mode string, workers int) (*lshServer, error) {
	p, metadata, err := readLSHProfile(snapshot)
	if err != nil {
		return nil, err
	}
	srs, err := readVerifierSRS(srsPath)
	if err != nil {
		return nil, err
	}
	if srs.DegreeX*srs.DegreeY*srs.DegreeZ*srs.DegreeT != p.PaddedLength {
		return nil, errors.New("SRS dimensions mismatch")
	}
	s := &lshServer{profile: p, srs: srs, proj: makeLSHProjections(p), workers: workers}
	cs, dx := make([]kzh4Commitment, p.Tables), make([][]bls.G1Affine, p.Tables)
	for t := range cs {
		c, o, err := readLSHArtifact(snapshotArtifact(snapshot, t), srs)
		if err != nil {
			return nil, err
		}
		cs[t], dx[t] = c, o.DX
	}
	switch mode {
	case "verifier":
		s.verifier, err = prepareVerifier(srs, cs, dx)
		if err != nil {
			return nil, err
		}
	case "prover":
		s.polys = make([]*preparedPolynomial, p.Tables)
		digest, err := fileDigest(srsPath)
		if err != nil {
			return nil, err
		}
		err = parallelTables(p.Tables, workers, func(t int) error {
			binding, err := cacheBinding(metadata, digest, snapshotPoly(snapshot, t))
			if err != nil {
				return err
			}
			c, aux, err := readLSHCache(snapshotCache(snapshot, t), binding, srs)
			if err != nil {
				return err
			}
			if !c.C.Equal(&cs[t].C) || !sameDX(aux.DX, dx[t]) {
				return errors.New("cached state does not match snapshot")
			}
			coeff, err := readScalarVectorCxx(snapshotPoly(snapshot, t))
			if err != nil {
				return err
			}
			s.polys[t], err = preparePolynomial(srs, multilinearPolynomial{numVariables: log2Exact(p.PaddedLength), evaluations: coeff}, c, aux)
			return err
		})
		if err != nil {
			return nil, err
		}
	default:
		return nil, errors.New("mode must be prover or verifier")
	}
	return s, nil
}

func serveLSH(snapshot, srsPath, mode string, workers int) error {
	start := time.Now()
	s, err := loadLSHServer(snapshot, srsPath, mode, workers)
	if err != nil {
		return err
	}
	// Reclaim initialization garbage before announcing readiness; included in preprocessing.
	debug.FreeOSMemory()
	if path := os.Getenv("LSH_CPU_PROFILE"); path != "" {
		f, err := os.Create(path)
		if err != nil {
			return err
		}
		defer f.Close()
		if err := pprof.StartCPUProfile(f); err != nil {
			return err
		}
		defer pprof.StopCPUProfile()
	}
	enc := json.NewEncoder(os.Stdout)
	if err := enc.Encode(map[string]any{"ready": true, "mode": mode, "initialization_sec": time.Since(start).Seconds(), "peak_rss_bytes": peakRSSBytes(), "workers": workers}); err != nil {
		return err
	}
	scanner := bufio.NewScanner(os.Stdin)
	scanner.Buffer(make([]byte, 65536), 1<<20)
	for scanner.Scan() {
		start := time.Now()
		var req lshRequest
		result := map[string]any{}
		err := json.Unmarshal(scanner.Bytes(), &req)
		if err == nil {
			switch req.Op {
			case "prove":
				if mode != "prover" {
					err = errors.New("not a prover process")
				} else {
					result, err = s.prove(req)
				}
			case "verify":
				if mode != "verifier" {
					err = errors.New("not a verifier process")
				} else {
					result, err = s.verifyRequest(req)
				}
			case "labels":
				err = validateLSHQuery(s.profile, req.Query)
				if err == nil {
					labels := make([]string, s.profile.Tables)
					for t := range labels {
						v := lshLabel(s.profile, s.proj[t], req.Query)
						labels[t] = v.String()
					}
					result["labels"] = labels
				}
			default:
				err = errors.New("unknown operation")
			}
		}
		if result == nil {
			result = map[string]any{}
		}
		result["id"], result["ok"], result["response_sec"], result["peak_rss_bytes"] = req.ID, err == nil, time.Since(start).Seconds(), peakRSSBytes()
		if err != nil {
			result["error"] = err.Error()
		}
		if err := enc.Encode(result); err != nil {
			return err
		}
	}
	return scanner.Err()
}

func (s *lshServer) prove(req lshRequest) (map[string]any, error) {
	if err := validateLSHQuery(s.profile, req.Query); err != nil {
		return nil, err
	}
	if req.Proof == "" {
		return nil, errors.New("proof path required")
	}
	start := time.Now()
	n := s.profile.Tables
	p := lshProof{Kind: "lsh_query_public_evaluation_v1", Labels: make([]string, n), Values: make([]string, n), Openings: make([]string, n), Artifacts: make([]string, n), Nonzero: true}
	proofs := make([]kzh4Opening, n)
	nonzero := make([]bool, n)
	err := parallelTables(n, s.workers, func(t int) error {
		label := lshLabel(s.profile, s.proj[t], req.Query)
		point, denom, err := univariatePoint(label, log2Exact(s.profile.PaddedLength))
		if err != nil {
			return err
		}
		o, value, err := s.polys[t].openPrepared(s.srs, point)
		if err != nil {
			return err
		}
		var eval fr.Element
		eval.Mul(&value, &denom)
		proofs[t] = o
		nonzero[t] = !eval.IsZero()
		p.Labels[t], p.Values[t], p.Openings[t], p.Artifacts[t] = label.String(), eval.String(), value.String(), queryArtifact(t)
		return nil
	})
	if err != nil {
		return nil, err
	}
	for _, ok := range nonzero {
		if !ok {
			p.Nonzero = false
		}
	}
	computeSeconds := time.Since(start).Seconds()
	if !p.Nonzero {
		return map[string]any{"classifier_accepted": false, "opening_count": 0, "compute_sec": computeSeconds}, nil
	}
	serializeStart := time.Now()
	if err := os.MkdirAll(filepath.Join(filepath.Dir(req.Proof), "openings"), 0755); err != nil {
		return nil, err
	}
	var bytes int64
	for t := range proofs {
		path := filepath.Join(filepath.Dir(req.Proof), queryArtifact(t))
		if err := writeArtifact(path, s.polys[t].commitment, proofs[t]); err != nil {
			return nil, err
		}
		stat, err := os.Stat(path)
		if err != nil {
			return nil, err
		}
		bytes += stat.Size()
	}
	if err := writeJSON(req.Proof, p); err != nil {
		return nil, err
	}
	stat, err := os.Stat(req.Proof)
	if err != nil {
		return nil, err
	}
	bytes += stat.Size()
	return map[string]any{"classifier_accepted": true, "opening_count": n, "compute_sec": computeSeconds, "serialization_sec": time.Since(serializeStart).Seconds(), "proof_size_bytes": bytes}, nil
}

func canonicalScalar(s string) (fr.Element, error) {
	var x fr.Element
	if _, err := x.SetString(s); err != nil {
		return x, err
	}
	if x.String() != s {
		return x, errors.New("noncanonical field element")
	}
	return x, nil
}

func (s *lshServer) verifyRequest(req lshRequest) (map[string]any, error) {
	if err := validateLSHQuery(s.profile, req.Query); err != nil {
		return nil, err
	}
	info, err := os.Stat(req.Proof)
	if err != nil {
		return nil, err
	}
	if info.Size() > 1<<20 {
		return nil, errors.New("oversized proof metadata")
	}
	raw, err := os.ReadFile(req.Proof)
	if err != nil {
		return nil, err
	}
	var p lshProof
	if err := json.Unmarshal(raw, &p); err != nil {
		return nil, err
	}
	n := s.profile.Tables
	if p.Kind != "lsh_query_public_evaluation_v1" || len(p.Labels) != n || len(p.Values) != n || len(p.Openings) != n || len(p.Artifacts) != n || !p.Nonzero {
		return nil, errors.New("invalid proof metadata")
	}
	err = parallelTables(n, s.workers, func(t int) error {
		if p.Artifacts[t] != queryArtifact(t) {
			return errors.New("invalid table artifact mapping")
		}
		label := lshLabel(s.profile, s.proj[t], req.Query)
		if p.Labels[t] != label.String() {
			return errors.New("query label mismatch")
		}
		eval, err := canonicalScalar(p.Values[t])
		if err != nil {
			return err
		}
		if eval.IsZero() {
			return errors.New("zero evaluation does not prove non-membership")
		}
		value, err := canonicalScalar(p.Openings[t])
		if err != nil {
			return err
		}
		point, denom, err := univariatePoint(label, log2Exact(s.profile.PaddedLength))
		if err != nil {
			return err
		}
		var expected fr.Element
		expected.Mul(&value, &denom)
		if !expected.Equal(&eval) {
			return errors.New("univariate evaluation mismatch")
		}
		c, o, err := s.verifier.readOpening(filepath.Join(filepath.Dir(req.Proof), queryArtifact(t)), t)
		if err != nil {
			return err
		}
		return s.verifier.verify(t, point, value, c, o)
	})
	if err != nil {
		return nil, err
	}
	return map[string]any{"valid": true, "opening_count": n}, nil
}
