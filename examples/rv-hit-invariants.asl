rvHitInvariants[[1,5,8],7];
rvKamekoRank[[1,5,8],7];
rvHitInvariantKameko[[1,5,8],7];
rvHitInvariants[[1,5,8],9];
rvHitInvariantKameko[[1,5,8],9];
rvHitInvariants[[1,5,8,13],7];

// Swapping the variables changes this representative by Sq^1(x2*x7).
let fixed = rvHitInvariant[[2,7],3,0];
let swapped = add(rvmon[[2,7]]{0,3},add(rvmon[[2,7]]{2,1},rvmon[[2,7]]{3,0}));
assert add(fixed,swapped) == act(sq[1],rvmon[[2,7]]{1,1});
let invariant = \p : RVPoly([2,7],3) => rvHitInvariantQ(p);
assert invariant(fixed) == S.hi;
assert invariant(rvmon[[2,7]]{3,0}) == S.lo;
assert invariant(add(fixed,swapped)) == S.hi;
