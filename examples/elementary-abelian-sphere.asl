// Four copies of the nontrivial character give the antipodal 3-sphere.
eabSphereDims[[7],[1,1,1,1],2,0];
eabSphereDims[[7],[1,1,1,1],3,0];
let degreeTwo = eabHGen[[7],2,0,0];
let torsion = eabSphereInclusion[[1,1,1,1]](degreeTwo);
assert torsion == eabSphereGen[[7],[1,1,1,1],2,0,0];
let double = \x : EAbSphereH([7],[1,1,1,1],2,0) => add(x,x);
assert double(torsion) == zero[EAbSphereH([7],[1,1,1,1],2,0)];
assert neg(torsion) == torsion;

let top = eabSphereGen[[7],[1,1,1,1],3,0,0];
let rep = eabSphereRep(top);
let a = eabSphereBase(rep);
let b = eabSphereFiber(rep);
assert eabSphereClass(rep) == top;
assert add(top,neg(top)) == zero[EAbSphereH([7],[1,1,1,1],3,0)];
assert eabSpherePack[[7],[1,1,1,1],3,0](a,b) == rep;
let integration = eabSphereIntegrate(top);
let unit = eabHGen[[7],0,0,0];
assert eabHCup(integration,integration) == eabHScale[4](unit);
show integration;
let euler = eabEulerZ[[7]]{1,1,1,1};
let after = eabSphereEulerAfterNull(top);
assert after == neg(a);
assert eabZD(after) == eabZCup(euler,b);
show after;

let before = eabSphereEulerBeforeNull[[1,1,1,1]](unit);
let boundary = eabSphereD(before);
assert eabSphereBase(boundary) == euler;
assert eabSphereFiber(boundary) == zero[EAbCochain([7],1,0)];
assert eabSphereClass(boundary) == zero[EAbSphereH([7],[1,1,1,1],4,0)];
assert eabSphereD(eabSpherePrimitive(boundary)) == boundary;
assert eabSphereD(boundary) == zero[EAbSphereCochain([7],[1,1,1,1],5,0)];
show before;
eabSphereGysin[[7],[1,1,1,1],2,0];
eabSphereGysin[[7],[1,1,1,1],3,0];
eabSphereGysin[[7],[1,1,1,1],4,0];

// The orientation character changes the top group of the antipodal 2-sphere.
eabSphereDims[[7],[1,1,1],2,0];
eabSphereDims[[7],[1,1,1],2,1];

// The nonzero mixed line restricts to its kernel, with the restricted twist.
eabSphereDims[[2,5],[3],1,2];
eabSphereDims[[2,5],[3],2,3];

// A trivial character gives a split cone; pack and project its fiber class.
eabSphereDims[[2,5],[0,1],2,0];
let fiber = eabHGen[[2,5],1,1,0];
let split = eabSpherePack[[2,5],[0,1],2,0](zero[EAbCochain([2,5],2,0)],eabZRep(fiber));
assert eabSphereIntegrate(eabSphereClass(split)) == fiber;

// Nontrivial Euler classes in ranks two and three.
eabSphereDims[[2,5],[1,2,3],2,0];
eabSphereDims[[2,5],[1,2,3],4,0];
eabSphereDims[[2,5,7],[1,2,3,4,5,6,7],6,0];
