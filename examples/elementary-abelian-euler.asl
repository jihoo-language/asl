let x = eabZTerm[[2,5],0,1]{1,1};
let dx = add(eabZTerm[[2,5],0,-2]{1,2},eabZTerm[[2,5],0,2]{2,1});
assert eabZD(x) == dx;
assert eabZD(dx) == zero[EAbCochain([2,5],4,0)];
assert eabZMod2(dx) == zero[RVPoly([2,5],3)];

// The odd boundary is 1-g in the resolution.
let line = eabEulerZ[[7]]{1};
assert line == eabZTerm[[7],1,-1]{1};
assert eabZD(eabEulerDoubleNull[[7]]{1}) == add(line,line);
assert eabEulerZ[[7]]{0,1} == zero[EAbCochain([7],2,1)];

let e = eabEulerZ[[0,1,2]]{1,2,3,4,5,6,7};
let h = eabEulerDoubleNull[[0,1,2]]{1,2,3,4,5,6,7};
assert eabZD(e) == zero[EAbCochain([0,1,2],8,0)];
assert eabZD(h) == add(e,e);
let minusTwo = rvCycloRat[1](rvCycloScale[-2](rvCyclo[1,0]));
assert eabZCoeff{2,3,2}(e) == minusTwo;

plumbing Ell{-2,-2,-2,-2,-3}{{0,1},{0,2},{0,3},{0,4}};
let dickson = plumbEuler[Ell,[0,1,2],0]{0,0,0,0,1}{1,2,3,4,5,6,7};
assert eabZMod2(e) == dickson;
show e;
show eabZCoeff{2,3,2}(e);
show dickson;
