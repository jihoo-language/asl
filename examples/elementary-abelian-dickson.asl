// The rank-three generators are ordered by the powers of T in F_3(T).
let q0 = dicksonMon[[0,1,2]]{1,0,0};
let q1 = dicksonMon[[0,1,2]]{0,1,0};
let q2 = dicksonMon[[0,1,2]]{0,0,1};
assert act(sq[1],dicksonExpand(q1)) == dicksonExpand(q0);
assert act(sq[1],dicksonExpand(q2)) == zero[RVPoly([0,1,2],5)];
assert act(sq[1],dicksonExpand(q0)) == zero[RVPoly([0,1,2],8)];

// Sq^1-closed Dickson polynomials have unique positive integral lifts.
let liftTwo = dicksonIntegral(q2);
assert eabZMod2(eabZRep(liftTwo)) == dicksonExpand(q2);
assert dicksonOfClass(liftTwo) == q2;
let euler = eabZClass(eabEulerZ[[0,1,2]]{1,2,3,4,5,6,7});
assert dicksonIntegral(q0) == euler;
assert dicksonOfClass(euler) == q0;
assert eabIsEssential(euler) == S.hi;
assert eabIsParabolic(euler) == S.hi;
let mixed = dicksonMul(q0,q2);
let liftMixed = dicksonIntegral(mixed);
assert liftMixed == eabHCup(euler,liftTwo);
assert dicksonOfClass(liftMixed) == mixed;
assert eabIsEssential(liftMixed) == S.hi;
assert eabIsParabolic(liftMixed) == S.hi;

// Sq^1(q1) is nonzero, but its square and the cube of q2 lift.
let q1square = dicksonMul(q1,q1);
let q2cube = dicksonMul(dicksonMul(q2,q2),q2);
let sum = add(q1square,q2cube);
assert dicksonExpand(q1square) == rvMul(dicksonExpand(q1),dicksonExpand(q1));
assert dicksonOfClass(dicksonIntegral(q1square)) == q1square;
assert dicksonIntegral(sum) == add(dicksonIntegral(q1square),dicksonIntegral(q2cube));
assert add(sum,neg(sum)) == zero[Dickson([0,1,2],12)];
show dicksonDecompose(dicksonExpand(sum));

// The weighted grade 12 has two basis monomials.
let normalize = \u : Dickson([0,1,2],12) => dicksonDecompose(dicksonExpand(u));
assert normalize == (\u : Dickson([0,1,2],12) => u);
assert normalize(q1square) == q1square;
assert normalize(q2cube) == q2cube;
assert normalize(sum) == sum;
card (\u : Dickson([0,1,2],12) => S.hi);
card (\u : Dickson([0,1,2],5) => S.hi);
card (\u : Dickson([],0) => S.hi);
card (\u : Dickson([],5) => S.hi);

let constant = dicksonMon[[]]{};
assert dicksonMul(constant,constant) == constant;
assert dicksonExpand(constant) == rvmon[[]]{};
let rankOne = dicksonMon[[5]]{1};
let rankOneSquare = dicksonMul(rankOne,rankOne);
assert act(sq[1],dicksonExpand(rankOne)) == dicksonExpand(rankOneSquare);
assert dicksonOfClass(dicksonIntegral(rankOneSquare)) == rankOneSquare;
