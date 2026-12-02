// The fiber of multiplication by six has Z/6 in degree two.
eabTwisted U[]{(1,0)}{};
let one = eabZTerm[[],0,1]{};
let six = eabZTerm[[],0,6]{};
let f = eabTwHomEntry[U,U,0,0,0,0](six);
let fc = eabTwExtClass(f);
eabTwFiber SixFiber(eabTwExtRep(fc));
eabTwDims[SixFiber,2,0];
eabTwFiberTriangle[SixFiber,1,0];

let p = eabTwFiberProjection[SixFiber];
let i = eabTwFiberInclusion[SixFiber];
let h = eabTwFiberHomotopy[SixFiber];
let j = eabTwFiberLift[SixFiber];
assert eabTwHomD(h) == eabTwHomCompose(p,f);
assert eabTwHomD(j) == eabTwHomCompose(f,i);
assert eabTwHomCompose(i,p) == zero[EAbTwHom(U,U,1,0)];
assert eabTwExtCompose(eabTwExtClass(p),fc) == zero[EAbTwExt(SixFiber,U,0,0)];
assert eabTwExtCompose(fc,eabTwExtClass(i)) == zero[EAbTwExt(U,SixFiber,1,0)];
let u7 = eabTwClass(eabTwEmbed[U,1,0,0](eabZTerm[[],0,7]{}));
let residue = eabTwExtAct(eabTwExtClass(i),u7);
assert residue == eabTwGen[SixFiber,2,0,0];
eabTwWitness[SixFiber,2,0,0];
show residue;

// A nonzero degree-minus-one map has differential six times inclusion.
eabTwisted Six[]{(1,0),(0,0)}{(0,1,six)};
let w = eabTwHomEntry[U,Six,-1,0,1,0](one);
let difference = eabTwHomD(w);
assert difference == eabTwHomEntry[U,Six,0,0,0,0](six);
eabTwFiber Old(zero[EAbTwHom(U,Six,0,0)]);
eabTwFiber New(difference);
let t = eabTwFiberGauge[Old,New](w);
let inverse = eabTwFiberGauge[New,Old](neg(w));
assert eabTwHomD(t) == zero[EAbTwHom(Old,New,1,0)];
assert eabTwHomCompose(t,inverse) == eabTwHomId[Old];
assert eabTwHomCompose(inverse,t) == eabTwHomId[New];
let origin = eabTwEmbed[Old,1,0,2](one);
let moved = eabTwHomAct(t,origin);
assert moved == add(eabTwEmbed[New,1,0,1](one),eabTwEmbed[New,1,0,2](one));
assert eabTwD(moved) == zero[EAbTwCochain(New,2,0)];
let change = \x : EAbTwH(Old,2,0) => eabTwExtAct(eabTwExtClass(t),x);
let undo = \x : EAbTwH(New,2,0) => eabTwExtAct(eabTwExtClass(inverse),x);
assert (\x : EAbTwH(Old,2,0) => undo(change(x))) == (\x : EAbTwH(Old,2,0) => x);

// A defining character shifts the K summands, even when the fiber is acyclic.
eabTwisted Trivial[5]{(0,0)}{};
eabTwisted Signed[5]{(0,1)}{};
let chi = eabTwHomEntry[Trivial,Signed,0,1,0,0](eabZTerm[[5],0,1]{0});
eabTwFiber CharacterFiber(chi);
eabTwFiberTriangle[CharacterFiber,1,1];
assert eabTwHomD(eabTwFiberHomotopy[CharacterFiber])
    == eabTwHomCompose(eabTwFiberProjection[CharacterFiber],chi);
