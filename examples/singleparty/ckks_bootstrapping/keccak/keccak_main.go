package main

/*
This file contains the main implementation of the homomorphic Keccak function using the utilities defined in keccak_utils.go.
*/

import (
	"flag"
	"fmt"
	"math"
	"strings"
	"time"

	"github.com/tuneinsight/lattigo/v6/circuits/ckks/bootstrapping"
	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
)

// 24 rounds with θ, ρ+π, χ, ι (+ periodic refresh on packed state)
func keccakF1600Arith(h *he, btpEval *bootstrapping.Evaluator, state [KeccakSide][KeccakSide]*rlwe.Ciphertext, verbose bool) ([KeccakSide][KeccakSide]*rlwe.Ciphertext, KeccakTimings) {
	rcVecs := rcVectors64(h.effectiveMsgBases())

	var thetaTime, rhoPiTime, chiTime, refreshTime time.Duration
	var s2cTime, c2sTime, evalModTime, packTime, unPackTime time.Duration

	for round := range 24 {
		if verbose {
			fmt.Printf("Start Keccak round %d\n", round)
			fmt.Printf("Before the round, Log2(max_error) = %0.2f\n", maxLog2Residue(h, state[0][0], h.params))
		}

		// θ
		start := time.Now()
		keccakTheta(h, &state)
		thetaTime += time.Since(start)

		// ρ and π
		start = time.Now()
		B := keccakRhoPi(h, &state)
		rhoPiTime += time.Since(start)

		// χ :  b ^ (~c & d)  ==  b + (d - c*d)
		start = time.Now()
		state = keccakChi(h, B)
		chiTime += time.Since(start)

		// ι
		keccakIota(h, &state, rcVecs[round])

		if verbose {
			fmt.Printf("After the round, Log2(max_error) = %0.2f\n", maxLog2Residue(h, state[0][0], h.params))
			fmt.Printf("Start Refresh...")
		}
		// Refresh (bootstrapping with packing/unpacking)
		start = time.Now()
		must(PackedRefreshStateMod2(h, btpEval, &state, &s2cTime, &c2sTime, &evalModTime, &packTime, &unPackTime))
		refreshTime += time.Since(start)
		if verbose {
			fmt.Printf("done. End of the round.\n\n")
		}
	}

	if verbose {
		fmt.Printf("Cumulative time over 24 rounds:\n")
		fmt.Printf("Theta:     %v\n", thetaTime)
		fmt.Printf("Rho+Pi:    %v\n", rhoPiTime)
		fmt.Printf("Chi:       %v\n", chiTime)
		fmt.Printf("Refreshing:%v\n", refreshTime)

		fmt.Printf("\nCumulative bootstrapping times over 24 calls:\n")
		fmt.Printf("SlotsToCoeffs (S2C): %v\n", s2cTime)
		fmt.Printf("CoeffsToSlots (C2S): %v\n", c2sTime)
		fmt.Printf("EvalMod:             %v\n", evalModTime)

		fmt.Printf("\nPacking & Unpacking bootstrapping times over 24 calls:\n")
		fmt.Printf("Packing:   %v\n", packTime)
		fmt.Printf("Unpacking: %v\n", unPackTime)
	}

	return state, KeccakTimings{
		Theta:   thetaTime,
		RhoPi:   rhoPiTime,
		Chi:     chiTime,
		Refresh: refreshTime,
		S2C:     s2cTime,
		C2S:     c2sTime,
		EvalMod: evalModTime,
		Pack:    packTime,
		Unpack:  unPackTime,
	}
}

func main() {
	msgFlag := flag.String("msg", "abc", "message to hash (as UTF-8 text by default)")
	msgListFlag := flag.String("msg-list", "", "semicolon-separated list of messages to hash in parallel SIMD mode (max 8)")
	reps := flag.Int("reps", 1, "number of repetitions for averaging timings")
	verbose := flag.Bool("verbose", false, "print per-run cumulative timings")
	flag.Parse()

	msgTexts := []string{*msgFlag}
	if *msgListFlag != "" {
		msgTexts = strings.Split(*msgListFlag, ";")
	}
	if len(msgTexts) == 0 || len(msgTexts) > MaxPackedMsgs {
		fmt.Printf("\033[31m Invalid number of messages: \033[0m got %d, expected 1..%d\n", len(msgTexts), MaxPackedMsgs)
		return
	}

	msgs := make([][]byte, len(msgTexts))
	msgBases := make([]int, len(msgTexts))
	for p, msgText := range msgTexts {
		msg := []byte(msgText)
		// Enforce "single-block only" invariant: need two padding bytes (0x06 and 0x80)
		if len(msg) > 1088/8-2 {
			fmt.Printf("\033[31m Message %d too long: \033[0m %d bytes; max %d for single Keccak block at rate %d bytes\n", p, len(msg), 1088/8-2, 1088/8)
			return
		}
		msgs[p] = msg
		msgBases[p] = p * MsgResidueStride
	}

	params, enc, dec, ecd, eval, btpEval := setupParamsAndKeys()
	h := &he{params: params, ecd: ecd, enc: enc, dec: dec, eval: eval, msgBases: msgBases}

	if len(msgTexts) == 1 {
		fmt.Printf("Input message: %s\n", msgTexts[0])
	} else {
		fmt.Printf("Input messages (packed SIMD=%d): %s\n", len(msgTexts), strings.Join(msgTexts, " | "))
	}

	// Prepare binary states from cleartext messages. Padding is done in clear.
	values := make([]ptState, len(msgs))
	for p, msg := range msgs {
		values[p] = msgToBinaryState(msg)
	}

	// Build an encrypted starting state with all messages packed in residue blocks.
	buildEncryptedState := func() (state [KeccakSide][KeccakSide]*rlwe.Ciphertext) {
		for x := 0; x < KeccakSide; x++ {
			for y := 0; y < KeccakSide; y++ {
				svals := make([]complex128, SlotStride*LaneSize)
				for p := range values {
					base := msgBases[p]
					for i := 0; i < LaneSize; i++ {
						svals[base+SlotStride*i] = complex(float64(values[p][x][y][i]), 0)
					}
				}
				pt := ckks.NewPlaintext(h.params, 4)
				must(h.ecd.Encode(svals, pt))
				ct, err := h.enc.EncryptNew(pt)
				must(err)
				state[x][y] = ct
			}
		}
		return
	}

	// Aggregate timings over repetitions
	var sum KeccakTimings
	var lastState [KeccakSide][KeccakSide]*rlwe.Ciphertext

	fullTimes := make([]time.Duration, 0, *reps) // wall-clock duration of the full 24-round permutation per run

	for i := 0; i < *reps; i++ {
		state := buildEncryptedState()

		fullStart := time.Now()
		state, t := keccakF1600Arith(h, btpEval, state, *verbose)
		elapsed := time.Since(fullStart)

		// accumulate
		sum.Add(t)

		fullTimes = append(fullTimes, elapsed)
		lastState = state
	}

	// Compute averages for components
	avg := sum.Average(*reps)

	// Compute mean & stddev for full permutation time across reps
	fullMean, fullStd := meanStdDuration(fullTimes)

	printTimingSummary(avg, fullMean, fullStd, *reps)

	// ---- Decrypt the last run's state back to binary to show digest(s) ----
	digestBits := make([][]uint8, len(msgs))
	for p := range digestBits {
		digestBits[p] = make([]uint8, 0, KeccakSide*KeccakSide*LaneSize)
	}
	for y := range KeccakSide {
		for x := range KeccakSide {
			ptlane := h.dec.DecryptNew(lastState[x][y])
			out := make([]complex128, lastState[x][y].Slots())
			must(h.ecd.Decode(ptlane, out))
			for p := range msgs {
				base := msgBases[p]
				for z := 0; z < LaneSize; z++ {
					i := base + SlotStride*z
					bit := uint8(math.Round(real(out[i])))
					digestBits[p] = append(digestBits[p], bit&1)
				}
			}
		}
	}
	// Pack bits into bytes and print first 32 bytes (SHA3-256 digest size) per message.
	for p := range msgs {
		digestBytes := make([]byte, len(digestBits[p])/8)
		for i := 0; i+7 < len(digestBits[p]); i += 8 {
			var b byte
			for j := 0; j < 8; j++ {
				b |= digestBits[p][i+j] << j
			}
			digestBytes[i/8] = b
		}
		if len(msgs) == 1 {
			fmt.Printf("Decrypted digest (hex) of last run: %x\n", digestBytes[:32])
			continue
		}
		fmt.Printf("Decrypted digest[%d] (hex) of last run: %x\n", p, digestBytes[:32])
	}
}
