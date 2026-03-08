package main

/*
This file contains HE utilities for the homomorphic Keccak implementation, in particular the packing/unpacking of the 5x5 state into a single ciphertext
and the refresh procedure using XBOOT.
*/

import (
	"math"
	"time"

	"github.com/tuneinsight/lattigo/v6/circuits/ckks/bootstrapping"
	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
)

// Rho offsets (rotations); mod LaneSize applied when used.
var R = [KeccakSide][KeccakSide]int{
	{0, 36, 3, 41, 18},
	{1, 44, 10, 45, 2},
	{62, 6, 43, 15, 61},
	{28, 55, 25, 21, 56},
	{27, 20, 39, 8, 14},
}

// 24 round constants for ι (LSB-first)
var RC = [24]uint64{
	0x0000000000000001, 0x0000000000008082, 0x800000000000808A, 0x8000000080008000,
	0x000000000000808B, 0x0000000080000001, 0x8000000080008081, 0x8000000000008009,
	0x000000000000008A, 0x0000000000000088, 0x0000000080008009, 0x000000008000000A,
	0x000000008000808B, 0x800000000000008B, 0x8000000000008089, 0x8000000000008003,
	0x8000000000008002, 0x8000000000000080, 0x000000000000800A, 0x800000008000000A,
	0x8000000080008081, 0x8000000000008080, 0x0000000080000001, 0x8000000080008008,
}

// he bundles common HE utilities for lanes
type he struct {
	params ckks.Parameters
	ecd    *ckks.Encoder
	enc    *rlwe.Encryptor
	dec    *rlwe.Decryptor
	eval   *ckks.Evaluator
	// Message base residues inside one SlotStride period, e.g. [0,32,...].
	msgBases []int
}

func (h *he) addLane(a, b *rlwe.Ciphertext) *rlwe.Ciphertext {
	ct, err := h.eval.AddNew(a, b)
	must(err)
	return ct
}

func (h *he) mulLane(a, b *rlwe.Ciphertext) *rlwe.Ciphertext {
	ct, err := h.eval.MulRelinNew(a, b)
	must(err)
	must(h.eval.Rescale(ct, ct))
	return ct
}

// strideRot converts a lane-rotation by r bits into a slot rotation.
func strideRot(r int) int { return -SlotStride * r }

func (h *he) rolLane(a *rlwe.Ciphertext, r int) *rlwe.Ciphertext {
	ct, err := h.eval.RotateNew(a, strideRot(r))
	must(err)
	return ct
}

// Add plaintext vector (0/1) to a lane ciphertext (ι step)
func (h *he) addConstLaneVec(a *rlwe.Ciphertext, v []complex128) *rlwe.Ciphertext {
	ct, err := h.eval.AddNew(a, v)
	must(err)
	return ct
}

func (h *he) effectiveMsgBases() []int {
	if len(h.msgBases) == 0 {
		return []int{0}
	}
	return h.msgBases
}

// Mask that keeps the residue blocks corresponding to all packed messages.
func buildResidueMask(eval *ckks.Evaluator, msgBases []int) []complex128 {
	slots := eval.GetParameters().MaxSlots()
	buf := make([]complex128, slots)
	keep := make(map[int]struct{}, len(msgBases))
	for _, base := range msgBases {
		if base < 0 || base >= SlotStride {
			panic("message base residue must be in [0, SlotStride)")
		}
		keep[base] = struct{}{}
	}
	for i := range slots {
		if _, ok := keep[i%SlotStride]; ok {
			buf[i] = 0.5
		}
	}
	return buf
}

// Precompute the 24 lane vectors (0/1) from RC
func rcVectors64(msgBases []int) [24][]complex128 {
	var out [24][]complex128
	if len(msgBases) == 0 {
		msgBases = []int{0}
	}
	for r := range 24 {
		v := make([]complex128, SlotStride*LaneSize)
		w := RC[r]
		for i := range LaneSize {
			bit := complex(0, 0)
			if (w>>uint(i))&1 == 1 {
				bit = 1
			}
			for _, base := range msgBases {
				v[base+SlotStride*i] = bit
			}
		}
		out[r] = v
	}
	return out
}

// PACK: add 25 lanes in disjoint residues using per-ct rotates.
func packSparse25(h *he, state *[KeccakSide][KeccakSide]*rlwe.Ciphertext) (*rlwe.Ciphertext, error) {
	var acc *rlwe.Ciphertext
	idx := 0
	for x := range KeccakSide {
		for y := range KeccakSide {
			off := idx // residues 0..24
			cur := (*state)[x][y]
			rot := cur
			var err error
			if off != 0 {
				if rot, err = h.eval.RotateNew(cur, off); err != nil {
					return nil, err
				}
			}
			// accumulate
			if acc == nil {
				acc = rot.CopyNew()
			} else if err = h.eval.Add(acc, rot, acc); err != nil {
				return nil, err
			}
			idx++
		}
	}
	h.eval.Add(acc, 1, acc)
	return acc, nil
}

// UNPACK with hoisting: rotate by all -off, mask residue 0, rescale.
func unpackTo25SparseHoisted(h *he, packedRef *rlwe.Ciphertext) ([KeccakSide][KeccakSide]*rlwe.Ciphertext, error) {
	var out [KeccakSide][KeccakSide]*rlwe.Ciphertext
	rotations := make([]int, KeccakSide*KeccakSide)
	for i := range rotations {
		rotations[i] = -i
	}
	rotMap, err := h.eval.RotateHoistedNew(packedRef, rotations)
	if err != nil {
		return out, err
	}
	mask0 := buildResidueMask(h.eval, h.effectiveMsgBases())
	idx := 0
	for x := range KeccakSide {
		for y := range KeccakSide {
			ctRot := rotMap[-idx]
			h.eval.Add(ctRot, 1, ctRot)
			ctMasked, err := h.eval.MulNew(ctRot, mask0)
			must(err)
			if err = h.eval.Rescale(ctMasked, ctMasked); err != nil {
				return out, err
			}
			out[x][y] = ctMasked
			idx++
		}
	}
	return out, nil
}

// Full refresh pipeline on the packed state.
func PackedRefreshStateMod2(h *he, btpEval *bootstrapping.Evaluator, state *[KeccakSide][KeccakSide]*rlwe.Ciphertext,
	s2cTime, c2sTime, evalModTime, packTime, unPackTime *time.Duration) error {

	start := time.Now()
	packed, err := packSparse25(h, state)
	*packTime += time.Since(start)
	must(err)
	packedRef, err := BootstrapCKKS(btpEval, packed, s2cTime, c2sTime, evalModTime)
	must(err)

	start = time.Now()
	recovered, err := unpackTo25SparseHoisted(h, packedRef)
	*unPackTime += time.Since(start)

	must(err)
	for x := range KeccakSide {
		for y := range KeccakSide {
			state[x][y] = recovered[x][y]
		}
	}
	return nil
}

func BootstrapCKKS(
	eval *bootstrapping.Evaluator,
	ct *rlwe.Ciphertext,
	s2cTime, c2sTime, evalModTime *time.Duration,
) (*rlwe.Ciphertext, error) {
	var err error

	start := time.Now()
	if ct, err = eval.SlotsToCoeffs(ct, nil); err != nil {
		return nil, err
	}
	*s2cTime += time.Since(start)

	if ct, _, err = eval.ScaleDown(ct); err != nil {
		return nil, err
	}
	if ct, err = eval.ModUp(ct); err != nil {
		return nil, err
	}

	start = time.Now()
	real, _, err := eval.CoeffsToSlots(ct)
	if err != nil {
		return nil, err
	}
	*c2sTime += time.Since(start)

	start = time.Now()
	ctOut, err := keccakEvalModAndScale(eval, real, math.Pi)
	*evalModTime += time.Since(start)
	if err != nil {
		return nil, err
	}

	return ctOut, nil
}
