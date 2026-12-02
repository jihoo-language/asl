rvHitDimension[[0],3];
rvHitDimension[[0,2],3];
rvHitDimension[[0,1,2],5];
rvKamekoRank[[0],3];
rvKamekoRank[[0,1],4];
rvKamekoRank[[0,1,2],3];
rvKamekoRank[[0,1,2],5];

let spike = rvmon[[0,1,2]]{3,1,1};
let first = act(sq[1],rvmon[[0,1,2]]{3,1,0});
let second = act(sq[2],rvmon[[0,1,2]]{3,0,0});
let p = add(spike,add(first,second));
assert add(rvHitNormal(p),add(act(sq[1],rvHitLift[1](p)),act(sq[2],rvHitLift[2](p)))) == p;
assert rvHitNormal(p) == spike;
assert rvHitLift[4](p) == zero[RVPoly([0,1,2],1)];
assert rvKameko(p) == rvmon[[0,1,2]]{1,0,0};
assert rvHitNormal(rvmon[[0,1,2]]{3,0,0}) == rvmon[[0,1,2]]{3,0,0};
assert rvKameko(rvmon[[0,1,2]]{3,0,0}) == zero[RVPoly([0,1,2],0)];
assert rvKameko(rvmon[[0,1,2]]{1,1,1}) == rvmon[[0,1,2]]{0,0,0};

// The Euler product on the three nonzero characters is Sq^1(xy).
plumbing Ell{-2,-2,-2,-2,-3}{{0,1},{0,2},{0,3},{0,4}};
let dickson = plumbEuler[Ell,[0,1],0]{0,0,0,0,1}{1,2,3};
let reconstruct = \f : RVPoly([0,1],3) => add(rvHitNormal(f),act(sq[1],rvHitLift[1](f)));
assert reconstruct(dickson) == dickson;
assert rvHitNormal(dickson) == zero[RVPoly([0,1],3)];
assert rvHitNormal(rvmon[[0,1]]{2,1}) == rvmon[[0,1]]{1,2};
assert rvHitLift[1](dickson) == rvmon[[0,1]]{1,1};
assert act(sq[1],rvHitLift[1](dickson)) == dickson;
