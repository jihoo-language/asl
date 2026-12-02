plumbing Ell{-2,-2,-2,-2,-3}{{0,1},{0,2},{0,3},{0,4}};

// The reflection exchanges (0,0,0,0,0) and (2,1,1,1,1) at level 0.
plumbInvolutiveBarcode[Ell,1,1]{0,0,0,0,1};
plumbInvolutiveBarcode[Ell,2,-1]{0,0,0,0,1};
plumbInvolutiveBarcode[Ell,2,0]{0,0,0,0,1};
plumbInvolutiveBarcode[Ell,2,1]{0,0,0,0,1};

let ordinary = plumbPersistentRank[Ell,0,0,1]{0,0,0,0,1};
assert ordinary == plumbInvolutiveRank[Ell,1,0,0,1]{0,0,0,0,1};
let degreeZero = plumbInvolutiveRank[Ell,2,0,0,1]{0,0,0,0,1};
let degreeMinusOne = plumbInvolutiveRank[Ell,2,-1,0,1]{0,0,0,0,1};
assert degreeZero == zero[RVCycloQ(1)];
assert degreeMinusOne == ordinary;
show degreeZero;
show degreeMinusOne;
