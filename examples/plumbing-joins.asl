plumbing Ell{-2,-2,-2,-2,-3}{{0,1},{0,2},{0,3},{0,4}};
let one = rvCycloRat[1](rvCyclo[1,0]);
let zeroQ = zero[RVCycloQ(1)];

// The two level-zero minima form an antipodal pair. Seven joins give S^6.
plumbJoinSpectral[Ell,7,8,0]{0,0,0,0,1};
let transgression = plumbJoinDifferentialRank[Ell,7,8,0,7,0,0]{0,0,0,0,1};
assert transgression == one;
show transgression;
assert plumbJoinDifferentialRank[Ell,7,8,0,6,0,0]{0,0,0,0,1} == zeroQ;
assert plumbJoinPage[Ell,7,8,0,7,0,0]{0,0,0,0,1} == one;
assert plumbJoinPage[Ell,7,8,0,7,7,6]{0,0,0,0,1} == one;
assert plumbJoinPage[Ell,7,8,0,8,0,0]{0,0,0,0,1} == zeroQ;
assert plumbJoinPage[Ell,7,8,0,8,7,6]{0,0,0,0,1} == zeroQ;

// One copy recovers the original sublevel spectral sequence.
assert plumbJoinPage[Ell,1,2,0,1,0,0]{0,0,0,0,1}
    == plumbPage[Ell,2,0,1,0,0]{0,0,0,0,1};
assert plumbJoinDifferentialRank[Ell,1,2,0,1,0,0]{0,0,0,0,1}
    == plumbDifferentialRank[Ell,2,0,1,0,0]{0,0,0,0,1};

// This connected sublevel is an interval with a fixed midpoint.
plumbing Interval{-2}{};
plumbJoinSpectral[Interval,2,4,0]{2};
plumbJoinSpectral[Ell,2,3,-1]{0,0,0,0,1};
