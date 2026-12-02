plumbing Point{-2}{};

// The fixed point contributes one class in odd degree for the trivial sign.
plumbTateZ[Point,1,0,-1,1]{0};
plumbTateWitness[Point,1,0,170141183460469231731687303715884105727,1,0]{0};
show plumbTateRank[Point,1,0,2,1]{0};

// The reflected interval has one class in even degree for the sign twist.
plumbTateZ[Point,1,0,-170141183460469231731687303715884105728,-1]{2};
show plumbTateRank[Point,1,0,-170141183460469231731687303715884105728,-1]{2};

plumbing Ell{-2,-2,-2,-2,-3}{{0,1},{0,2},{0,3},{0,4}};

// A finite free antipodal sphere has zero Tate homology in both parities.
plumbBorelZ[Ell,3,0,1,1]{0,0,0,0,1};
plumbTateZ[Ell,3,0,1,1]{0,0,0,0,1};
show plumbTateRank[Ell,4,0,-2,-1]{0,0,0,0,1};
