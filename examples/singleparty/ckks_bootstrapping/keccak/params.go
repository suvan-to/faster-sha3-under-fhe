package main

/*
This file contains the parameters for the homomorphic Keccak implementation and the key generation procedure.
*/
import (
	"fmt"

	"github.com/tuneinsight/lattigo/v6/circuits/ckks/bootstrapping"
	"github.com/tuneinsight/lattigo/v6/circuits/ckks/dft"
	"github.com/tuneinsight/lattigo/v6/circuits/ckks/mod1"
	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/ring"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
)

// ---- small helpers ----
func must(err error) {
	if err != nil {
		panic(err)
	}
}

// Tunable constants collected in one place.
const (
	LaneSize         = 64     // number of used bits per lane
	SlotStride       = 32 * 8 // spacing between used slots
	KeccakSide       = 5      // 5×5 state
	MsgResidueStride = 32     // per-message residue block stride inside one SlotStride period
	MaxPackedMsgs    = SlotStride / MsgResidueStride
)

// Parameter + key setup grouped into one function to keep main() short.
func setupParamsAndKeys() (params ckks.Parameters, enc *rlwe.Encryptor, dec *rlwe.Decryptor, ecd *ckks.Encoder, eval *ckks.Evaluator, btpEval *bootstrapping.Evaluator) {
	const LogDefaultScale = 41
	S2C := 27
	C2S := 29
	EM := LogDefaultScale + 1
	qiSlotsToCoeffs := []int{S2C, S2C, S2C} // 3 levels
	q0 := []int{LogDefaultScale + 1}
	qiCircuitSlots := []int{LogDefaultScale, LogDefaultScale} // 2 remaining levels after bootstrapping
	qiCoeffsToSlots := []int{C2S, C2S, C2S}                   // 3 levels
	qiEvalMod := []int{EM, EM, EM, EM, EM, EM, EM, EM}        // 8 levels

	LogQ := append(append(append(append(q0, qiSlotsToCoeffs...), qiCircuitSlots...), qiEvalMod...), qiCoeffsToSlots...)

	var err error
	params, err = ckks.NewParametersFromLiteral(ckks.ParametersLiteral{
		LogN:            15,
		LogQ:            LogQ,
		LogP:            []int{LogDefaultScale, LogDefaultScale, LogDefaultScale, LogDefaultScale, LogDefaultScale},
		LogDefaultScale: LogDefaultScale,
		Xs:              ring.Ternary{H: 256},
	})
	must(err)

	// Bootstrapping parameters
	CoeffsToSlotsParameters := dft.MatrixLiteral{
		Type:         dft.HomomorphicEncode,
		Format:       dft.RepackImagAsReal,
		LogSlots:     params.LogMaxSlots(),
		LevelQ:       params.MaxLevelQ(),
		LevelP:       params.MaxLevelP(),
		LogBSGSRatio: 1,
		Levels:       []int{1, 1, 1},
	}

	Mod1ParametersLiteral := mod1.ParametersLiteral{
		LevelQ:          params.MaxLevel() - CoeffsToSlotsParameters.Depth(true),
		LogScale:        LogDefaultScale + 1,
		Mod1Type:        mod1.CosDiscrete,
		Mod1Degree:      30, // 30
		DoubleAngle:     3,  // 3
		K:               16, // 16
		LogMessageRatio: 0,
		Mod1InvDegree:   0,
	}

	SlotsToCoeffsParameters := dft.MatrixLiteral{
		Type:         dft.HomomorphicDecode,
		LogSlots:     params.LogMaxSlots(),
		LogBSGSRatio: 1,
		LevelP:       params.MaxLevelP(),
		Levels:       []int{1, 1, 1},
	}
	SlotsToCoeffsParameters.LevelQ = len(SlotsToCoeffsParameters.Levels)

	btpParams := bootstrapping.Parameters{
		ResidualParameters:      params,
		BootstrappingParameters: params,
		SlotsToCoeffsParameters: SlotsToCoeffsParameters,
		Mod1ParametersLiteral:   Mod1ParametersLiteral,
		CoeffsToSlotsParameters: CoeffsToSlotsParameters,
		EphemeralSecretWeight:   32,
		CircuitOrder:            bootstrapping.DecodeThenModUp,
	}

	fmt.Printf("Bootstrapping parameters: logN=%d, logSlots=%d, H(%d; %d), sigma=%f, logQP=%f, levels=%d, scale=2^%d\n",
		btpParams.BootstrappingParameters.LogN(),
		btpParams.BootstrappingParameters.LogMaxSlots(),
		btpParams.BootstrappingParameters.XsHammingWeight(),
		btpParams.EphemeralSecretWeight,
		btpParams.BootstrappingParameters.Xe(),
		btpParams.BootstrappingParameters.LogQP(),
		btpParams.BootstrappingParameters.QCount(),
		btpParams.BootstrappingParameters.LogDefaultScale())

	// Keys

	kgen := rlwe.NewKeyGenerator(params)
	sk := kgen.GenSecretKeyNew()
	pk := kgen.GenPublicKeyNew(sk)
	rlk := kgen.GenRelinearizationKeyNew(sk)

	// Rotations: {±stride*R[x][y], ±(5x+y)} plus {1}
	rotSet := map[int]struct{}{1: {}}
	for x := range KeccakSide {
		for y := range KeccakSide {
			rot := strideRot(R[x][y])
			rotSet[rot] = struct{}{} // rotations used in ρ
			// rotations used for (un)packing
			rotSet[-(5*x + y)] = struct{}{}
			rotSet[5*x+y] = struct{}{}
		}
	}
	var rots []uint64
	for r := range rotSet {
		rots = append(rots, params.GaloisElement(r))
	}
	gal := kgen.GenGaloisKeysNew(rots, sk)
	evk := rlwe.NewMemEvaluationKeySet(rlk, gal...)

	// Tooling
	ecd = ckks.NewEncoder(params)
	enc = rlwe.NewEncryptor(params, pk)
	dec = rlwe.NewDecryptor(params, sk)
	eval = ckks.NewEvaluator(params, evk)

	// Bootstrapping evaluator
	btpEVK, _, err := btpParams.GenEvaluationKeys(sk)
	must(err)
	btpEval, err = bootstrapping.NewEvaluator(btpParams, btpEVK)
	must(err)
	return
}
