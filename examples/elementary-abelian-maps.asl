// Two maps pull the same class to different values under one abstraction.
eabMapData[[0],[2],0,0];
let pull = \f : EAbMap([0],[2],0,0) => eabHPullAlong(f,eabHGen[[2],2,0,0]);
let collapse = eabMapAt[[0],[2],0,0,0];
let rename = eabMapAt[[0],[2],0,0,1];
assert pull(collapse) == zero[EAbH([0],2,0)];
assert pull(rename) == eabHGen[[0],2,0,0];
show pull(collapse);
show pull(rename);

// Nonzero twists travel with the source and target of each map.
let f = eabMap[[1,4],[7,9],1]{2,3};
let g = eabMapInv(f);
assert g == eabMap[[7,9],[1,4],2]{3,1};
assert eabMapCompose(f,g) == eabMapId[[1,4],2];
assert eabMapCompose(g,f) == eabMapId[[7,9],1];
let h = eabMap[[7,9],[6],1]{1};
let i = eabMap[[6],[2,5],3]{1,0};
assert eabMapCompose(eabMapCompose(f,h),i) == eabMapCompose(f,eabMapCompose(h,i));
let fZero = eabMap[[1,4],[7,9],1]{2,0};
let fOne = eabMap[[1,4],[7,9],1]{2,1};
assert eabMapHeap(f,fZero,fOne) == eabMap[[1,4],[7,9],1]{2,2};
assert eabHPullAlong(f,eabZClass(eabEulerZ[[7,9]]{1})) == eabZClass(eabEulerZ[[1,4]]{2});
let twistedRaw = eabZTerm[[7,9],1,3]{0,2};
assert eabZD(eabZPullAlong(f,twistedRaw)) == eabZPullAlong(f,eabZD(twistedRaw));

// Pullback through a composite is strict on classes; here the cochains differ by a boundary.
let a = eabMap[[0,1],[0,1],0]{1,1};
let b = eabMap[[0,1],[0,1],0]{0,3};
let ab = eabMapCompose(a,b);
let c = eabZTerm[[0,1],0,1]{0,2};
let pullRaw = \k : EAbMap([0,1],[0,1],0,0) => eabZPullAlong(k,c);
let staged = eabZPullAlong(a,pullRaw(b));
let composed = pullRaw(ab);
assert staged == eabZTerm[[0,1],0,2]{2,0};
assert composed == zero[EAbCochain([0,1],2,0)];
let difference = add(staged,neg(composed));
let witness = eabZPrimitive(difference);
assert eabZD(witness) == difference;
assert eabHPullAlong(a,eabHPullAlong(b,eabZClass(c))) == eabHPullAlong(ab,eabZClass(c));
show witness;

eabMapData[[1],[],1,0];
eabMapData[[],[],0,0];
assert eabMapInv(eabMapId[[],0]) == eabMapAt[[],[],0,0,0];
