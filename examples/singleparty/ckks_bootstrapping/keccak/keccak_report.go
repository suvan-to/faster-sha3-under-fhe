package main

import (
	"fmt"
	"math"
	"time"

	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/schemes/ckks"
)

// KeccakTimings stores cumulative timings for one full KeccakF1600 run (24 rounds).
type KeccakTimings struct {
	Theta   time.Duration
	RhoPi   time.Duration
	Chi     time.Duration
	Refresh time.Duration
	S2C     time.Duration
	C2S     time.Duration
	EvalMod time.Duration
	Pack    time.Duration
	Unpack  time.Duration
}

// Add accumulates another timings struct into the receiver.
func (t *KeccakTimings) Add(other KeccakTimings) {
	t.Theta += other.Theta
	t.RhoPi += other.RhoPi
	t.Chi += other.Chi
	t.Refresh += other.Refresh
	t.S2C += other.S2C
	t.C2S += other.C2S
	t.EvalMod += other.EvalMod
	t.Pack += other.Pack
	t.Unpack += other.Unpack
}

// Average returns the average timings over n runs.
func (t KeccakTimings) Average(n int) KeccakTimings {
	if n <= 0 {
		return KeccakTimings{}
	}
	d := time.Duration(n)
	return KeccakTimings{
		Theta:   t.Theta / d,
		RhoPi:   t.RhoPi / d,
		Chi:     t.Chi / d,
		Refresh: t.Refresh / d,
		S2C:     t.S2C / d,
		C2S:     t.C2S / d,
		EvalMod: t.EvalMod / d,
		Pack:    t.Pack / d,
		Unpack:  t.Unpack / d,
	}
}

func printTimingSummary(avg KeccakTimings, fullMean, fullStd time.Duration, reps int) {
	fmt.Printf("\nAverage timings over %d repetitions (repetition = full 24-round Keccak):\n", reps)
	fmt.Printf("+---------------------------+----------------------------+\n")
	fmt.Printf("|Operation in a Keccak round| Average duration per call  |\n")
	fmt.Printf("+---------------------------+----------------------------+\n")
	fmt.Printf("| Theta                     | %s                  |\n", secs(avg.Theta))
	fmt.Printf("| Rho+Pi                    | %s                  |\n", secs(avg.RhoPi))
	fmt.Printf("| Chi                       | %s                  |\n", secs(avg.Chi))
	fmt.Printf("| Refresh                   | %s                  |\n", secs(avg.Refresh))
	fmt.Printf("|   S2C (bootstrapping)     |    %s               |\n", secs(avg.S2C))
	fmt.Printf("|   C2S (bootstrapping)     |    %s               |\n", secs(avg.C2S))
	fmt.Printf("|   EvalMod (bootstrapping) |    %s               |\n", secs(avg.EvalMod))
	fmt.Printf("|   Packing                 |    %s               |\n", secs(avg.Pack))
	fmt.Printf("|   Unpacking               |    %s               |\n", secs(avg.Unpack))
	fmt.Printf("+---------------------------+---------------------------+\n")

	fmt.Printf("\nFull Keccak (24 rounds) execution time averaged across %d runs:\n", reps)
	fmt.Printf("+-------------------------------+-----------+\n")
	fmt.Printf("| Metric                        |  Value    |\n")
	fmt.Printf("+-------------------------------+-----------+\n")
	fmt.Printf("| Mean                          | %s |\n", secs(fullMean))
	if reps > 1 {
		fmt.Printf("| Standard Deviation            | %s |\n", secs(fullStd))
	}
	fmt.Printf("+-------------------------------+-----------+\n")
}

// Decrypts a ciphertext, computes max(|slot_i - round(slot_i)|), and returns log2 of this value.
func maxLog2Residue(h *he, ct *rlwe.Ciphertext, params ckks.Parameters) float64 {
	slots := params.N() >> 1
	out := make([]complex128, slots)
	must(h.ecd.Decode(h.dec.DecryptNew(ct), out))

	maxResidue := 0.0
	for i := 0; i < slots; i++ {
		res := math.Abs(real(out[i]) - math.Round(real(out[i])))
		if res > maxResidue {
			maxResidue = res
		}
	}
	if maxResidue == 0 {
		return -math.Inf(1) // log2(0) is -Inf
	}
	return math.Log2(maxResidue)
}

// meanStdDuration computes mean and (sample) standard deviation of durations.
func meanStdDuration(ds []time.Duration) (mean time.Duration, std time.Duration) {
	if len(ds) == 0 {
		return 0, 0
	}

	// Compute mean in float64 nanoseconds.
	var sum float64
	vals := make([]float64, len(ds))
	for i, d := range ds {
		v := float64(d.Nanoseconds())
		vals[i] = v
		sum += v
	}
	m := sum / float64(len(vals))

	// Sample standard deviation (n-1); fall back to 0 when n == 1.
	if len(vals) == 1 {
		return time.Duration(m) * time.Nanosecond, 0
	}
	var sq float64
	for _, v := range vals {
		diff := v - m
		sq += diff * diff
	}
	variance := sq / float64(len(vals)-1)
	return time.Duration(m) * time.Nanosecond, time.Duration(math.Sqrt(variance)) * time.Nanosecond
}

func secs(d time.Duration) string { // fixed 3 decimals, seconds
	return fmt.Sprintf("%7.3f s", d.Seconds())
}
