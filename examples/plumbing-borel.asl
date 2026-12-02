plumbing Ell{-2,-2,-2,-2,-3}{{0,1},{0,2},{0,3},{0,4}};

// The fourfold join of the exchanged minima gives an antipodal 3-sphere.
plumbBorelZ[Ell,4,0,1,1]{0,0,0,0,1};
plumbBorelZ[Ell,4,0,3,1]{0,0,0,0,1};
plumbBorelZ[Ell,4,0,0,-1]{0,0,0,0,1};
plumbBorelZ[Ell,4,0,2,-1]{0,0,0,0,1};
plumbBorelWitness[Ell,4,0,2,-1,0]{0,0,0,0,1};

let one = rvCycloRat[1](rvCyclo[1,0]);
let two = rvCycloRat[1](rvCycloScale[2](rvCyclo[1,0]));
assert plumbBorelFreeRank[Ell,4,0,3,1]{0,0,0,0,1} == one;
assert plumbBorelTorsionOrder[Ell,4,0,1,1,0]{0,0,0,0,1} == two;
assert plumbBorelFreeRank[Ell,4,0,4,1]{0,0,0,0,1} == zero[RVCycloQ(1)];

// The covectors 0 and 2 give a fixed point and a reflected interval.
plumbing Edge{-2}{};
plumbBorelZ[Edge,1,0,1,1]{0};
plumbBorelZ[Edge,1,0,1,1]{2};
plumbBorelWitness[Edge,1,0,1,1,0]{0};
