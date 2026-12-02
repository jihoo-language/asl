// The degree-seven free extension over rank-three Dickson invariants.
let q0 = dicksonMon[[1,4,7]]{1,0,0};
let q1 = dicksonMon[[1,4,7]]{0,1,0};
let q2 = dicksonMon[[1,4,7]]{0,0,1};
let one = dicksonMon[[1,4,7]]{0,0,0};
let u = parDicksonMon[[1,4,7],5]{1,0,0};
let u3 = parDicksonMon[[1,4,7],5]{3,0,0};
let u7 = parDicksonMon[[1,4,7],5]{7,0,0};
let c0 = parDicksonMon[[1,4,7],5]{0,1,0};
let c1 = parDicksonMon[[1,4,7],5]{0,0,1};
assert parDicksonBaseCoeff[1](u) == one;
assert parDicksonBaseCoeff[0](c1) == q2;
assert parDicksonBaseCoeff[4](c1) == one;
assert parDicksonBaseCoeff[1](c1) == zero[Dickson([1,4,7],3)];

// The relative relation u^7 + q2*u^3 + q1*u + q0 = 0 in the stabilizer ring.
let term2 = parDicksonMul(u3,parDicksonRestrict[5](q2));
let term1 = parDicksonMul(u,parDicksonRestrict[5](q1));
let relation = add(add(u7,term2),add(term1,parDicksonRestrict[5](q0)));
assert relation == zero[ParDickson([1,4,7],5,7)];
show relation;
assert parDicksonTrace(u) == zero[Dickson([1,4,7],1)];
assert parDicksonTrace(u7) == q0;
assert parDicksonNorm(u) == q0;
assert parDicksonOrbitCoeff[4](u) == q2;
assert parDicksonOrbitCoeff[6](u) == q1;
assert parDicksonOrbitCoeff[7](u) == q0;
assert parDicksonNorm(c0) == dicksonMon[[1,4,7]]{6,0,0};
assert parDicksonNorm(c1) == add(dicksonMon[[1,4,7]]{0,4,1},dicksonMon[[1,4,7]]{4,0,0});

// A mixed expression with five nonzero interior orbit coefficients.
let f = parDicksonMul(u,c1);
let norm = \x : ParDickson([1,4,7],5,5) => parDicksonNorm(x);
assert norm(f) == dicksonMul(q0,parDicksonNorm(c1));
assert norm(zero[ParDickson([1,4,7],5,5)]) == zero[Dickson([1,4,7],35)];
let embedded = parDicksonRestrict[5](q2);
assert parDicksonTrace(embedded) == q2;
assert parDicksonTrace(parDicksonMul(c1,embedded)) == dicksonMul(q2,q2);
assert parDicksonTrace(add(c1,embedded)) == zero[Dickson([1,4,7],4)];
assert parDicksonNorm(embedded) == dicksonMon[[1,4,7]]{0,0,7};
show parDicksonTrace(f);
show parDicksonOrbitCoeff[2](f);
show parDicksonOrbitCoeff[3](f);
show parDicksonOrbitCoeff[4](f);
show parDicksonOrbitCoeff[5](f);
show parDicksonOrbitCoeff[6](f);
show norm(f);
