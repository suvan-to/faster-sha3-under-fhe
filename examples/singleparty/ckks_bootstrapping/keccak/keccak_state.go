package main

import "encoding/binary"

// Keccak state lane and state types
type ptLane [LaneSize]uint8
type ptState [KeccakSide][KeccakSide]ptLane

// Cleartext padding and state absorption (rate = 1088 bits)
func msgToBinaryState(msg []byte) ptState {
	const rB = 1088 / 8

	p := append([]byte{}, msg...)
	p = append(p, 0x06)
	p = append(p, make([]byte, (rB-1-len(p)%rB+rB)%rB)...)
	p = append(p, 0x80)
	var s ptState
	for off := 0; off < len(p); off += rB {
		b, bi := p[off:off+rB], 0
		for y := range KeccakSide {
			for x := range KeccakSide {
				if bi += 8; bi > rB {
					continue
				}
				u := binary.LittleEndian.Uint64(b[bi-8 : bi])
				for i := range LaneSize {
					s[x][y][i] ^= uint8((u >> uint(i)) & 1)
				}
			}
		}
	}
	return s
}
