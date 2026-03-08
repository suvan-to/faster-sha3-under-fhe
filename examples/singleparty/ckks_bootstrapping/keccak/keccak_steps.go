package main

import "github.com/tuneinsight/lattigo/v6/core/rlwe"

func keccakTheta(h *he, state *[KeccakSide][KeccakSide]*rlwe.Ciphertext) {
	var c [KeccakSide]*rlwe.Ciphertext
	for x := range KeccakSide {
		col := (*state)[x][0].CopyNew()
		for y := 1; y < KeccakSide; y++ {
			col = h.addLane(col, (*state)[x][y])
		}
		c[x] = col
	}

	d := make([]*rlwe.Ciphertext, KeccakSide)
	for x := range KeccakSide {
		left := c[(x-1+KeccakSide)%KeccakSide]
		right := h.rolLane(c[(x+1)%KeccakSide], 1)
		d[x] = h.addLane(left, right)
	}

	for x := range KeccakSide {
		for y := range KeccakSide {
			(*state)[x][y] = h.addLane((*state)[x][y], d[x])
			h.eval.Add((*state)[x][y], -6, (*state)[x][y])
		}
	}
}

func keccakRhoPi(h *he, state *[KeccakSide][KeccakSide]*rlwe.Ciphertext) [KeccakSide][KeccakSide]*rlwe.Ciphertext {
	var b [KeccakSide][KeccakSide]*rlwe.Ciphertext
	for x := range KeccakSide {
		for y := range KeccakSide {
			b[y][(2*x+3*y)%KeccakSide] = h.rolLane((*state)[x][y], R[x][y])
		}
	}
	return b
}

func keccakChi(h *he, b [KeccakSide][KeccakSide]*rlwe.Ciphertext) [KeccakSide][KeccakSide]*rlwe.Ciphertext {
	var state [KeccakSide][KeccakSide]*rlwe.Ciphertext
	for x := range KeccakSide {
		for y := range KeccakSide {
			laneB := b[x][y].CopyNew()
			laneC := b[(x+1)%KeccakSide][y].CopyNew()
			laneD := b[(x+2)%KeccakSide][y].CopyNew()
			cd := h.mulLane(laneC, laneD)
			h.eval.SetScale(laneD, cd.Scale)
			term, err := h.eval.SubNew(laneD, cd)
			must(err)
			h.eval.SetScale(laneB, term.Scale)
			state[x][y] = h.addLane(laneB, term)
		}
	}
	return state
}

func keccakIota(h *he, state *[KeccakSide][KeccakSide]*rlwe.Ciphertext, rcVec []complex128) {
	(*state)[0][0] = h.addConstLaneVec((*state)[0][0], rcVec)
}
