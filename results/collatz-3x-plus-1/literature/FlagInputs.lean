import New.Corollaries.Subspace.BoxInequality

/-!
The declarations used in §§3–5 of rational-flag-bound.md.
Run against lsernau/abc-lean 6b1a33c1a32933e35fb9584b09ac00f74f4eea16.
This file inspects the external inputs. It states no Collatz theorem.
-/

#check Subspace.AuxiliaryParameters.exists_inVanishingRange
#check WittVanishing.Atlas.affineAbsLogHeight_lt
#check Subspace.AuxiliaryParameters.exists_isBalanced
#check Subspace.ghostComponent_mul_coeff_frameExpansion_mem
#check LogTangent.exists_aeval_mem_ball_of_eval_ne_zero
#check Valuation.le_one_of_aeval_mem_ball
#check WittJet.frameExpansion_frameExpansion
#check WittJet.frameExpansion_mem_weightLE
#check WittJet.hasSmallTerms_frameExpansion

#print axioms Subspace.AuxiliaryParameters.exists_inVanishingRange
#print axioms WittVanishing.Atlas.affineAbsLogHeight_lt
#print axioms Subspace.AuxiliaryParameters.exists_isBalanced
#print axioms Subspace.ghostComponent_mul_coeff_frameExpansion_mem
#print axioms LogTangent.exists_aeval_mem_ball_of_eval_ne_zero
#print axioms Valuation.le_one_of_aeval_mem_ball
#print axioms WittJet.frameExpansion_frameExpansion
#print axioms WittJet.frameExpansion_mem_weightLE
#print axioms WittJet.hasSmallTerms_frameExpansion
