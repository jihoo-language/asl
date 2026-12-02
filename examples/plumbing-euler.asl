plumbing Ell{-2,-2,-2,-2,-3}{{0,1},{0,2},{0,3},{0,4}};

let pair = plumbEuler[Ell,[0,1],0]{0,0,0,0,1}{1,2,3};
let x = rvmon[[0,1]]{1,0};
let y = rvmon[[0,1]]{0,1};
assert pair == rvMul(rvMul(x,y),add(x,y));
show pair;

let a = rvmon[[0,1,2]]{1,0,0};
let b = rvmon[[0,1,2]]{0,1,0};
let c = rvmon[[0,1,2]]{0,0,1};
let abc = rvMul(rvMul(a,b),c);
let remaining = rvMul(rvMul(add(a,b),add(a,c)),rvMul(add(b,c),add(add(a,b),c)));
let dickson = plumbEuler[Ell,[0,1,2],0]{0,0,0,0,1}{1,2,3,4,5,6,7};
assert dickson == rvMul(abc,remaining);
assert rvHasse[1,0,0](dickson) == add(rvmon[[0,1,2]]{0,2,4},rvmon[[0,1,2]]{0,4,2});
show dickson;

let sphere0 = plumbEuler[Ell,[7],0]{0,0,0,0,1}{1};
assert sphere0 == rvmon[[7]]{1};
show sphere0;
let relabeled = plumbEuler[Ell,[2,5],0]{0,0,0,0,1}{1,2,3};
assert relabeled == add(rvmon[[2,5]]{1,2},rvmon[[2,5]]{2,1});
show relabeled;
let trivial = plumbEuler[Ell,[2,5],0]{0,0,0,0,1}{1,0,3};
assert trivial == zero[RVPoly([2,5],3)];
show trivial;

plumbing Joined{-2,-2,-2,-2,-3,-2,-2,-2,-2,-3,-22}{
    {0,1},{0,2},{0,3},{0,4},{5,6},{5,7},{5,8},{5,9},{0,10},{5,10}
};
let circle = plumbEuler[Joined,[0,1],1]{0,0,0,0,1,0,0,0,0,1,-4}{3};
assert circle == add(rvmon[[0,1]]{2,0},rvmon[[0,1]]{0,2});
show circle;
