// Pull a signed cochain across groups with different ranks and labels.
let raw = add(eabZTerm[[2,5],3,3]{2,0}, eabZTerm[[2,5],3,-2]{1,1});
let pulled = eabZPull[[0,4,7]]{5,6}(raw);
assert eabZD(pulled) == eabZPull[[0,4,7]]{5,6}(eabZD(raw));
assert eabZPull[[2,5]]{1,2}(raw) == raw;
assert eabZMod2(pulled) == eabPolyPull[[0,4,7]]{5,6}(eabZMod2(raw));
assert eabZPull[[]]{0,0}(raw) == zero[EAbCochain([],2,0)];
assert eabZPull[[3]]{}(eabZTerm[[],0,7]{}) == eabZTerm[[3],0,7]{0};

// The degree-zero second block contributes its twist to transport.
let twisted = eabZTerm[[0,1],2,1]{1,0};
assert eabZPull[[0,1]]{1,1}(twisted) == eabZTerm[[0,1],1,-1]{1,0};

// Euler classes, reduction and the twisted Bockstein are natural.
let euler = eabEulerZ[[2,5]]{1,2};
let mappedEuler = eabEulerZ[[0,4,7]]{5,6};
assert eabHPull[[0,4,7]]{5,6}(eabZClass(euler)) == eabZClass(mappedEuler);
let p = rvmon[[2,5]]{1,0};
let beta = eabBockstein[2](p);
let pulledBeta = eabHPull[[0,4,7]]{5,6}(beta);
let substitute = \x : RVPoly([2,5],1) => eabPolyPull[[0,4,7]]{5,6}(x);
assert substitute(p) == add(rvmon[[0,4,7]]{1,0,0},rvmon[[0,4,7]]{0,0,1});
assert pulledBeta == eabBockstein[6](substitute(p));
let reducedBeta = eabZMod2(eabZRep(pulledBeta));
assert reducedBeta == eabPolyPull[[0,4,7]]{5,6}(eabZMod2(eabZRep(beta)));
let secondForm = add(rvmon[[0,4,7]]{1,0,0},rvmon[[0,4,7]]{0,1,0});
assert reducedBeta == rvMul(substitute(p),secondForm);
let pullEuler = \h : EAbH([2,5],1,2) => eabHPull[[0,4,7]]{5,6}(h);
assert pullEuler(eabZClass(eabEulerZ[[2,5]]{2})) == eabZClass(eabEulerZ[[0,4,7]]{6});

// Product naturality on classes has an explicit signed coboundary on cochains.
let a = eabEulerZ[[0,1]]{2};
let b = eabEulerZ[[0,1]]{1};
let pullProduct = eabZPull[[0,1]]{1,1}(eabZCup(a,b));
let productPulls = eabZCup(eabZPull[[0,1]]{1,1}(a),eabZPull[[0,1]]{1,1}(b));
assert pullProduct == eabZTerm[[0,1],0,-1]{2,0};
assert productPulls == eabZTerm[[0,1],0,1]{2,0};
let productDifference = add(pullProduct,neg(productPulls));
let productWitness = eabZPrimitive(productDifference);
assert eabZD(productWitness) == productDifference;
assert eabHPull[[0,1]]{1,1}(eabHCup(eabZClass(a),eabZClass(b))) == eabHCup(eabHPull[[0,1]]{1,1}(eabZClass(a)),eabHPull[[0,1]]{1,1}(eabZClass(b)));
show productWitness;

// The composed binary matrix has rows (0,0). The staged cochain pull has a boundary.
let c = eabZTerm[[0,1],0,1]{0,2};
let staged = eabZPull[[0,1]]{1,1}(eabZPull[[0,1]]{0,3}(c));
let composed = eabZPull[[0,1]]{0,0}(c);
assert staged == eabZTerm[[0,1],0,2]{2,0};
assert composed == zero[EAbCochain([0,1],2,0)];
let compositionDifference = add(staged,neg(composed));
let compositionWitness = eabZPrimitive(compositionDifference);
assert eabZD(compositionWitness) == compositionDifference;
let classC = eabZClass(c);
assert eabHPull[[0,1]]{1,1}(eabHPull[[0,1]]{0,3}(classC)) == eabHPull[[0,1]]{0,0}(classC);
show compositionWitness;
