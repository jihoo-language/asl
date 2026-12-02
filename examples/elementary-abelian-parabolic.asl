// Essential dimensions and their fixed subspaces for the full stabilizer.
eabParabolic[[3,8],5,0];
eabParabolic[[3,8],7,0];
eabParabolic[[3,8],6,2];
eabParabolic[[0,1,2],7,0];
eabParabolic[[0,1,2],9,0];
eabParabolic[[0,1,2],10,5];
eabParabolic[[7],1,1];

let dicksonClass = eabZClass(eabEulerZ[[0,1,2]]{1,2,3,4,5,6,7});
assert dicksonClass == eabParabolicGen[[0,1,2],7,0,0];
assert eabDicksonQuotient(dicksonClass) == rvmon[[0,1,2]]{0,0,0};
eabParabolicWitness(dicksonClass);

// The shear x3 -> x3+x8 fixes the character x8 (mask 2).
let fixed = eabParabolicGen[[3,8],6,2,0];
let quotient = eabDicksonQuotient(fixed);
assert eabIsParabolic(fixed) == S.hi;
assert eabHPull[[3,8]]{3,2}(fixed) == fixed;
assert eabPolyPull[[3,8]]{3,2}(quotient) == quotient;
show quotient;

// The swap fixes the trivial coefficient character and moves this integral class.
let d = eabZClass(eabEulerZ[[3,8]]{1,2,3});
let xSquared = eabBockstein[0](rvmon[[3,8]]{1,0});
let moved = eabHCup(d,xSquared);
assert eabIsEssential(moved) == S.hi;
assert eabIsParabolic(moved) == S.lo;
let swap = eabMap[[3,8],[3,8],0]{2,1};
let movedImage = eabHPullAlong(swap,moved);
assert movedImage == eabHCup(d,eabBockstein[0](rvmon[[3,8]]{0,1}));
eabParabolicWitness(moved);
let movement = add(movedImage,moved);
let checkFixed = \v : EAbH([3,8],5,0) => eabIsParabolic(v);
assert checkFixed(movement) == S.lo;
assert checkFixed(add(moved,moved)) == S.hi;
show movement;

// A different class fails on a hyperplane before testing automorphisms.
let hyperplane = eabMap[[3],[3,8],0]{1,0};
assert eabHPullAlong(hyperplane,xSquared) == eabHGen[[3],2,0,0];
assert eabIsParabolic(xSquared) == S.lo;
eabParabolicWitness(xSquared);

let rankOne = eabParabolicGen[[7],1,1,0];
let detect = \v : EAbH([7],1,1) => eabIsParabolic(v);
assert detect(rankOne) == S.hi;
eabParabolicWitness(rankOne);
