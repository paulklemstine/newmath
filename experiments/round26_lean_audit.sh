#!/usr/bin/env bash
# Round 26 read-only Lean claim audit.  Does not modify ~/lean or ~/newmath/lean.
set -u
LEAN=/home/raver1975/newmath/lean
echo "Round 26 Lean audit (read-only; $(date -u +%Y-%m-%dT%H:%M:%SZ))"
echo
echo "== Files referenced by round26/latest-paper.tex =="
for f in \
  "$LEAN/berggren-zeta/BerggrenZeta/BoundaryCorrection.lean" \
  "$LEAN/berggren-zeta/BerggrenZeta/PerronKernel.lean" \
  "$LEAN/berggren-zeta/BerggrenZeta/ClosedForm.lean" \
  "$LEAN/catalog-additions/Computation/BerggrenHyperbolicGeodesics.lean" \
  "$LEAN/rational-scale/RationalScale/RootSystemHeightZeta.lean" \
  "$LEAN/gln-artin/GlnArtin/Arithmetic.lean" \
  "$LEAN/mzv/Mzv/ShuffleTwoTwo.lean"; do
  if [ -f "$f" ]; then echo "EXISTS  $f"; else echo "MISSING $f"; fi
done
echo
echo "== Forbidden-keyword scan in project sources (excluding .lake) =="
cd "$LEAN"
find berggren-zeta/BerggrenZeta rational-scale/RationalScale gln-artin/GlnArtin \
     mzv/Mzv catalog-additions/Algebra catalog-additions/Computation \
     -name '*.lean' -print0 2>/dev/null |
  xargs -0 grep -nE '\b(sorry|admit|native_decide|axiom)\b' || true
echo
echo "== Key declaration scopes =="
grep -nE '^(theorem|lemma) (boundary_partition|interiorOppPart_card|oddOddInteriorPart_card|perron_)' \
  "$LEAN/berggren-zeta/BerggrenZeta/BoundaryCorrection.lean" \
  "$LEAN/berggren-zeta/BerggrenZeta/PerronKernel.lean" 2>/dev/null || true
echo
echo "== BoundaryCorrection / PerronKernel / RationalScale absence check =="
[ -e "$LEAN/rational-scale/RationalScale/BoundaryCorrection.lean" ] && echo "unexpected RationalScale/BoundaryCorrection.lean" || echo "no RationalScale/BoundaryCorrection.lean (as audited)"
echo
echo "== GlnArtin conditional class-number declarations =="
grep -nE 'Quad5ClassNumberInputs|Quad23ClassNumberInputs|classNumber_quad(5|23)|exists_isHilbertClassField' \
  "$LEAN/gln-artin/GlnArtin/Arithmetic.lean" | head -20
echo
echo "== native_decide counts =="
grep -c 'native_decide' "$LEAN/catalog-additions/Algebra/BerggrenPellComplete.lean" || true
grep -c 'native_decide' "$LEAN/mzv/Mzv/ShuffleTwoTwo.lean" || true
echo
echo "== Engine/build artifacts present (not rebuilt) =="
for d in berggren-zeta rational-scale gln-artin catalog-additions mzv; do
  [ -d "$LEAN/$d/.lake/build" ] && echo "built tree exists: $d/.lake/build" || echo "no .lake/build: $d"
done
