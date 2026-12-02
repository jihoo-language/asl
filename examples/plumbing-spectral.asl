plumbing Ell{-2,-2,-2,-2,-3}{{0,1},{0,2},{0,3},{0,4}};

// The two exchanged minima give rank one from each layer to the next.
plumbSpectral[Ell,3,0]{0,0,0,0,1};
show plumbPage[Ell,3,0,1,0,0]{0,0,0,0,1};
show plumbDifferentialRank[Ell,3,0,1,0,0]{0,0,0,0,1};

plumbing Joined{-2,-2,-2,-2,-3,-2,-2,-2,-2,-3,-22}{
    {0,1},{0,2},{0,3},{0,4},{5,6},{5,7},{5,8},{5,9},{0,10},{5,10}
};

// The degree-one class at level 1 receives a second differential.
plumbSpectral[Joined,3,1]{0,0,0,0,1,0,0,0,0,1,-4};
assert plumbDifferentialRank[Joined,3,1,1,0,0]{0,0,0,0,1,0,0,0,0,1,-4} == zero[RVCycloQ(1)];
let second = plumbDifferentialRank[Joined,3,1,2,0,0]{0,0,0,0,1,0,0,0,0,1,-4};
assert second == plumbPage[Joined,3,1,2,0,0]{0,0,0,0,1,0,0,0,0,1,-4};
assert second == plumbPage[Joined,3,1,2,2,1]{0,0,0,0,1,0,0,0,0,1,-4};
show second;
show plumbPage[Joined,3,1,3,2,1]{0,0,0,0,1,0,0,0,0,1,-4};
