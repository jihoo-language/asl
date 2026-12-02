// A mixed character u=x0+x2, with C0=x0*x2 in this adapted frame.
let u = parDicksonMon[[0,2],3]{1,0};
let c = parDicksonMon[[0,2],3]{0,1};
let expanded = parDicksonExpand(c);
assert expanded == rvmon[[0,2]]{1,1};
assert parDicksonDecompose[3](expanded) == c;
assert eabPolyPull[[0,2]]{2,1}(expanded) == expanded;
let moved = eabPolyPull[[0,2]]{3,2}(expanded);
assert moved == add(expanded,rvmon[[0,2]]{0,2});
assert add(c,c) == zero[ParDickson([0,2],3,2)];
assert neg(c) == c;

let full0 = dicksonMon[[0,2]]{1,0};
let full1 = dicksonMon[[0,2]]{0,1};
assert parDicksonRestrict[3](full0) == parDicksonMul(u,c);
assert parDicksonRestrict[3](full1) == add(c,parDicksonMul(u,u));
assert parDicksonExpand(parDicksonRestrict[3](full1)) == dicksonExpand(full1);
let identity = \x : ParDickson([0,2],3,2) => x;
assert identity(add(c,parDicksonMul(u,u))) == parDicksonRestrict[3](full1);

let signed = parDicksonIntegral[1](c);
assert signed == eabBockstein[3](rvmon[[0,2]]{0,1});
assert parDicksonOfClass[3](signed) == c;
assert parDicksonIntegral[0](parDicksonMul(u,c)) == eabZClass(eabEulerZ[[0,2]]{1,2,3});
betti ParDickson([0,2],3,2);
show c;
show moved;

// The actual fixed-essential subgroup in degree twelve has two basis classes.
eabParabolic[[0,1,2],12,1];
let a = eabParabolicGen[[0,1,2],12,1,0];
let b = eabParabolicGen[[0,1,2],12,1,1];
let qa = parDicksonDecompose[1](eabDicksonQuotient(a));
let qb = parDicksonDecompose[1](eabDicksonQuotient(b));
assert qa == parDicksonMon[[0,1,2],1]{1,0,1};
assert qb == parDicksonMon[[0,1,2],1]{5,0,0};
let d = parDicksonRestrict[1](dicksonMon[[0,1,2]]{1,0,0});
assert parDicksonOfClass[1](a) == parDicksonMul(d,qa);
assert parDicksonOfClass[1](b) == parDicksonMul(d,qb);
assert parDicksonIntegral[1](parDicksonOfClass[1](add(a,b))) == add(a,b);
show qa;
show qb;

// A mixed sign character has a one-dimensional fixed subspace in degree ten.
eabParabolic[[0,1,2],10,5];
let mixedClass = eabParabolicGen[[0,1,2],10,5,0];
let mixedQ = parDicksonDecompose[5](eabDicksonQuotient(mixedClass));
let mixedCoordinates = parDicksonMon[[0,1,2],5]{4,1,0};
assert mixedQ == parDicksonMon[[0,1,2],5]{3,0,0};
assert parDicksonOfClass[5](mixedClass) == mixedCoordinates;
assert parDicksonIntegral[1](mixedCoordinates) == mixedClass;
show mixedQ;

// In rank one there is only u. This degree-64 function has a finite domain.
let wrap = \x : ParDickson([7],1,64) => parDicksonExpand(x);
let high = parDicksonMon[[7],1]{64};
assert wrap(high) == rvmon[[7]]{64};
assert wrap(zero[ParDickson([7],1,64)]) == zero[RVPoly([7],64)];
assert parDicksonRestrict[1](dicksonMon[[7]]{64}) == high;
assert parDicksonOfClass[1](parDicksonIntegral[0](high)) == high;
betti ParDickson([7],1,64);
let mixedHigh = parDicksonMon[[0,1,2],5]{64,0,0};
assert parDicksonExpand(mixedHigh) == add(rvmon[[0,1,2]]{64,0,0},rvmon[[0,1,2]]{0,0,64});
show mixedHigh;
