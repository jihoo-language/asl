plumbing Ell{-2,-2,-2,-2,-3}{{0,1},{0,2},{0,3},{0,4}};

// The three nonzero characters give the degree-three Dickson polynomial.
let d = plumbEuler[Ell,[0,1],0]{0,0,0,0,1}{1,2,3};
let x = rvmon[[0,1]]{1,0};
let y = rvmon[[0,1]]{0,1};
let xy = rvMul(x,y);
let q = add(rvmon[[0,1]]{2,0},add(xy,rvmon[[0,1]]{0,2}));
assert d == add(rvmon[[0,1]]{2,1},rvmon[[0,1]]{1,2});
assert act(sq[0],d) == d;
assert act(sq[1],d) == zero[RVPoly([0,1],4)];
let middle = act(sq[2],d);
assert middle == rvMul(d,q);
let top = act(sq[3],d);
assert top == rvMul(d,d);
assert act(sq[4],d) == zero[RVPoly([0,1],7)];
assert act(zero[A(2)],d) == zero[RVPoly([0,1],5)];
assert act(sq[2],zero[RVPoly([0,1],3)]) == zero[RVPoly([0,1],5)];
show d;
show middle;
show top;

// The admissible word Sq^2 Sq^1 acts first by Sq^1.
let operate = \theta : A(3) => \p : RVPoly([0,1],2) => act(theta,p);
assert operate(mul(sq[2],sq[1]))(xy) == middle;
assert act(sq[3],rvMul(d,x)) == add(rvMul(top,x),rvMul(middle,act(sq[1],x)));

// Both terms of the reduced Adem product contribute x^10 and cancel.
let fifth = rvmon[[0]]{5};
assert act(sq[5],fifth) == rvmon[[0]]{10};
assert act(mul(sq[4],sq[1]),fifth) == rvmon[[0]]{10};
assert act(mul(sq[2],sq[3]),fifth) == zero[RVPoly([0],10)];

// Lucas parity handles the large binary digits without scanning exponents.
assert act(sq[1],rvmon[[0,1]]{1073741824,1}) == rvmon[[0,1]]{1073741824,2};
assert act(sq[536870912],rvmon[[0]]{1073741823}) == rvmon[[0]]{1610612735};

// For the degree-seven Dickson polynomial, the degree-four factor is
// q^2 + z^4 + q*z^2 + d*z, with q and d extended to three variables.
let d3 = plumbEuler[Ell,[0,1,2],0]{0,0,0,0,1}{1,2,3,4,5,6,7};
let z = rvmon[[0,1,2]]{0,0,1};
let d2 = add(rvmon[[0,1,2]]{2,1,0},rvmon[[0,1,2]]{1,2,0});
let q2 = add(rvmon[[0,1,2]]{2,0,0},add(rvmon[[0,1,2]]{1,1,0},rvmon[[0,1,2]]{0,2,0}));
let q4 = add(rvMul(q2,q2),add(rvmon[[0,1,2]]{0,0,4},add(rvMul(q2,rvmon[[0,1,2]]{0,0,2}),rvMul(d2,z))));
assert act(sq[4],d3) == rvMul(d3,q4);
