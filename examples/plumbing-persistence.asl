plumbing Ell{-2,-2,-2,-2,-3}{{0,1},{0,2},{0,3},{0,4}};

// Two components at level 0 merge at level 1.
plumbBarcode[Ell,-1]{0,0,0,0,1};
plumbBarcode[Ell,0]{0,0,0,0,1};
plumbBarcode[Ell,1]{0,0,0,0,1};
let merged = plumbPersistentRank[Ell,0,0,1]{0,0,0,0,1};
assert add(merged, merged) == plumbPersistentRank[Ell,0,0,0]{0,0,0,0,1};
show merged;

// Two stars joined by vertex 10. The degree-one class dies at level 2.
plumbing Joined{-2,-2,-2,-2,-3,-2,-2,-2,-2,-3,-22}{
    {0,1},{0,2},{0,3},{0,4},{5,6},{5,7},{5,8},{5,9},{0,10},{5,10}
};
plumbBarcode[Joined,1]{0,0,0,0,1,0,0,0,0,1,-4};
plumbBarcode[Joined,2]{0,0,0,0,1,0,0,0,0,1,-4};
show plumbPersistentRank[Joined,1,1,1]{0,0,0,0,1,0,0,0,0,1,-4};
show plumbPersistentRank[Joined,1,1,2]{0,0,0,0,1,0,0,0,0,1,-4};
