package main

import (
	"fmt"
	"math/cmplx"

	"github.com/tuneinsight/lattigo/v6/circuits/ckks/bootstrapping"
	"github.com/tuneinsight/lattigo/v6/core/rlwe"
	"github.com/tuneinsight/lattigo/v6/utils/bignum"
)

// keccakEvalModAndScale computes cosine
func keccakEvalModAndScale(eval *bootstrapping.Evaluator, ct *rlwe.Ciphertext, scaling complex128) (ctOut *rlwe.Ciphertext, err error) {
	mod1Eval := eval.Mod1Evaluator
	evm := mod1Eval.Parameters

	if ct.Level() < evm.LevelQ {
		return nil, fmt.Errorf("cannot Evaluate: ct.Level() < Mod1Parameters.LevelQ")
	}

	if ct.Level() > evm.LevelQ {
		mod1Eval.DropLevel(ct, ct.Level()-evm.LevelQ)
	}

	ctOut = ct.CopyNew()
	ctOut.Scale = evm.ScalingFactor()

	// Compute the scale expected before the double-angle phase.
	qi := mod1Eval.GetParameters().Q()
	targetScale := ctOut.Scale
	for i := 0; i < evm.DoubleAngle; i++ {
		targetScale = targetScale.Mul(rlwe.NewScale(qi[ct.Level()-evm.Mod1Poly.Depth()-evm.DoubleAngle+i+1]))
		targetScale.Value.Sqrt(&targetScale.Value)
	}

	sqrt2pi := complex(evm.Sqrt2Pi, 0)

	var mod1Poly bignum.Polynomial
	if evm.Mod1InvPoly == nil {
		scaling = cmplx.Pow(scaling, complex(1/evm.IntervalShrinkFactor(), 0))

		mul := bignum.NewComplexMultiplier().Mul
		mod1Poly = evm.Mod1Poly.Clone()
		scalingPowBig := bignum.NewComplex().SetComplex128(scaling)

		for i := range mod1Poly.Coeffs {
			if mod1Poly.Coeffs[i] != nil {
				mul(mod1Poly.Coeffs[i], scalingPowBig, mod1Poly.Coeffs[i])
			}
		}

		sqrt2pi *= scaling
	} else {
		mod1Poly = evm.Mod1Poly
	}

	if ctOut, err = mod1Eval.PolynomialEvaluator.Evaluate(ctOut, mod1Poly, rlwe.NewScale(targetScale)); err != nil {
		return nil, fmt.Errorf("cannot Evaluate: %w", err)
	}

	for i := 0; i < evm.DoubleAngle; i++ {
		sqrt2pi *= sqrt2pi

		if err = mod1Eval.MulRelin(ctOut, ctOut, ctOut); err != nil {
			return nil, fmt.Errorf("cannot Evaluate: %w", err)
		}

		if err = mod1Eval.Add(ctOut, ctOut, ctOut); err != nil {
			return nil, fmt.Errorf("cannot Evaluate: %w", err)
		}

		if err = mod1Eval.Add(ctOut, -sqrt2pi, ctOut); err != nil {
			return nil, fmt.Errorf("cannot Evaluate: %w", err)
		}

		if err = mod1Eval.Rescale(ctOut, ctOut); err != nil {
			return nil, fmt.Errorf("cannot Evaluate: %w", err)
		}
	}

	if evm.Mod1InvPoly != nil {
		mul := bignum.NewComplexMultiplier().Mul
		mod1InvPoly := evm.Mod1InvPoly.Clone()
		scalingBig := bignum.NewComplex().SetComplex128(scaling)

		for i := range mod1InvPoly.Coeffs {
			if mod1InvPoly.Coeffs[i] != nil {
				mul(mod1InvPoly.Coeffs[i], scalingBig, mod1InvPoly.Coeffs[i])
			}
		}

		if ctOut, err = mod1Eval.PolynomialEvaluator.Evaluate(ctOut, mod1InvPoly, ctOut.Scale); err != nil {
			return nil, fmt.Errorf("cannot Evaluate: %w", err)
		}
	}

	ctOut.Scale = eval.BootstrappingParameters.DefaultScale()
	return ctOut, nil
}
