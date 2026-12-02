// On one-copy free complexes, the two maps are multiplication by two.
eabTwisted OneA[]{(1,0)}{};
eabTwisted OneB[]{(1,0)}{};
eabTwisted OneC[]{(1,0)}{};
let two = eabZTerm[[],0,2]{};
let f = eabTwHomEntry[OneA,OneB,0,0,0,0](two);
let g = eabTwHomEntry[OneB,OneC,0,0,0,0](two);
eabTwFiber FiberF(f);
eabTwFiber FiberG(g);
eabTwOctahedron TwoOct[CompositeFiber,NestedFiber](FiberF,FiberG);
eabTwOctReport[TwoOct];

let u = eabTwOctU[TwoOct];
let v = eabTwOctV[TwoOct];
let h = eabTwOctH[TwoOct];
let r = eabTwOctR[TwoOct];
let i = eabTwOctI[TwoOct];
let s = eabTwOctS[TwoOct];
assert eabTwHomD(u) == zero[EAbTwHom(FiberF,CompositeFiber,1,0)];
assert eabTwHomD(v) == zero[EAbTwHom(CompositeFiber,FiberG,1,0)];
assert eabTwHomD(h) == eabTwHomCompose(u,v);
assert eabTwHomD(r) == zero[EAbTwHom(NestedFiber,FiberG,0,0)];
assert eabTwHomD(i) == zero[EAbTwHom(FiberG,NestedFiber,2,0)];
assert eabTwHomCompose(i,r) == eabTwHomId[FiberG];
assert add(eabTwHomCompose(r,i),eabTwHomD(s)) == eabTwHomId[NestedFiber];
assert eabTwHomCompose(s,s) == zero[EAbTwHom(NestedFiber,NestedFiber,-2,0)];
assert eabTwHomCompose(s,r) == zero[EAbTwHom(NestedFiber,FiberG,-2,0)];
assert eabTwHomCompose(i,s) == zero[EAbTwHom(FiberG,NestedFiber,0,0)];

eabTwDims[FiberF,2,0];
eabTwDims[CompositeFiber,2,0];
eabTwDims[FiberG,2,0];
eabTwDims[NestedFiber,3,0];
let a = eabTwGen[FiberF,2,0,0];
let b = eabTwGen[CompositeFiber,2,0,0];
let c = eabTwGen[FiberG,2,0,0];
let double = add(b,b);
let uClass = eabTwExtClass(u);
let vClass = eabTwExtClass(v);
assert eabTwExtAct(uClass,a) == double;
assert eabTwExtAct(vClass,b) == c;
assert eabTwExtAct(vClass,double) == zero[EAbTwH(FiberG,2,0)];
let image = \x : EAbTwH(CompositeFiber,2,0) => eabTwExtAct(vClass,x);
assert image(double) == zero[EAbTwH(FiberG,2,0)];
assert eabTwExtAct(eabTwExtClass(r),eabTwExtAct(eabTwExtClass(i),c)) == c;
show eabTwExtAct(uClass,a);
show eabTwExtAct(vClass,b);

// These two-term complexes use a genuine degree-one off-diagonal entry
// in each map. The defining character of each map is nontrivial.
eabTwisted TermA[3]{(1,0),(0,0)}{(0,1,eabZTerm[[3],0,2]{0})};
eabTwisted TermB[3]{(1,0),(0,0)}{(0,1,eabZTerm[[3],0,6]{0})};
eabTwisted TermC[3]{(1,0),(0,0)}{(0,1,eabZTerm[[3],0,4]{0})};
let oddEntry = eabZTerm[[3],1,1]{1};
let signedF = add(
    eabTwHomEntry[TermA,TermB,0,1,0,0](eabZTerm[[3],1,3]{0}),
    add(eabTwHomEntry[TermA,TermB,0,1,1,0](oddEntry),
        eabTwHomEntry[TermA,TermB,0,1,1,1](eabZTerm[[3],1,1]{0}))
);
let signedG = add(
    eabTwHomEntry[TermB,TermC,0,1,0,0](eabZTerm[[3],1,2]{0}),
    add(eabTwHomEntry[TermB,TermC,0,1,1,0](oddEntry),
        eabTwHomEntry[TermB,TermC,0,1,1,1](eabZTerm[[3],1,3]{0}))
);
assert eabTwHomD(signedF) == zero[EAbTwHom(TermA,TermB,1,1)];
assert eabTwHomD(signedG) == zero[EAbTwHom(TermB,TermC,1,1)];
eabTwFiber SignedF(signedF);
eabTwFiber SignedG(signedG);
eabTwOctahedron SignedOct[SignedComposite,SignedNested](SignedF,SignedG);
assert eabTwHomGet[1,0](eabTwHomCompose(signedF,signedG)) == zero[EAbCochain([3],1,0)];
assert eabTwHomD(eabTwOctH[SignedOct])
    == eabTwHomCompose(eabTwOctU[SignedOct],eabTwOctV[SignedOct]);
assert add(eabTwHomCompose(eabTwOctR[SignedOct],eabTwOctI[SignedOct]),eabTwHomD(eabTwOctS[SignedOct]))
    == eabTwHomId[SignedNested];
eabTwOctReport[SignedOct];
