let one = eabZTerm[[],0,1]{};
let two = eabZTerm[[],0,2]{};
let six = eabZTerm[[],0,6]{};
eabTwisted BaseX[]{(0,0)}{};
eabTwisted BaseK[]{(1,0),(0,0)}{(0,1,six)};
let zx = zero[EAbTwHom(BaseX,BaseX,1,0)];
let zk = zero[EAbTwHom(BaseK,BaseK,1,0)];
let k1 = eabTwHomEntry[BaseK,BaseK,1,0,0,1](one);
let k2 = eabTwHomEntry[BaseK,BaseK,1,0,0,1](two);
let jet = eabTwDef[BaseK,0]{k1,zk,zk,zk};
eabTwDefObject X(eabTwDef[BaseX,0]{zx,zx,zx});
eabTwDefObject K(eabTwDefTruncate[3](jet));

// Over Z[t]/(t^4) the cokernel of 6+t is cyclic of order 1296.
eabDefDims[X,K,0,0];
eabDefDims[X,K,1,0];
eabDefDims[K,K,0,0];
eabDefDims[K,K,1,0];
eabDefWitness[X,K,1,0,0];
let choose = \p : One => eabTwHomEntry[BaseX,BaseK,1,0,0,0](one);
let lift = eabDefSeries[X,K,1,0]{(0,choose(One.pt))};
let x = eabDefClass(lift);
let minusSix = eabDefSeries[X,K,1,0]{(0,eabTwHomEntry[BaseX,BaseK,1,0,0,0](neg(six)))};
assert eabDefMulT(x) == eabDefClass(minusSix);
assert eabDefClass(eabDefRep(x)) == x;
assert eabDefCompose(eabDefId[X],lift) == lift;
assert eabDefCompose(lift,eabDefId[K]) == lift;
assert eabDefCompose(eabDefClass(eabDefId[X]),x) == x;
assert eabDefD(eabDefId[K]) == zero[EAbDefHom(K,K,1,0)];
assert eabDefMulT(eabDefMulT(eabDefMulT(eabDefMulT(x)))) == zero[EAbDefExt(X,K,1,0)];

let boundary = eabDefSeries[X,K,1,0]{(0,eabTwHomEntry[BaseX,BaseK,1,0,0,0](eabZTerm[[],0,1296]{}))};
let primitive = eabDefPrimitive(boundary);
assert eabDefD(primitive) == boundary;
assert eabTwHomGet[1,0](eabDefCoeff[0](primitive)) == eabZTerm[[],0,216]{};
assert eabTwHomGet[1,0](eabDefCoeff[1](primitive)) == eabZTerm[[],0,-36]{};
assert eabTwHomGet[1,0](eabDefCoeff[2](primitive)) == six;
assert eabTwHomGet[1,0](eabDefCoeff[3](primitive)) == neg(one);
show primitive;

// The cyclic factors depend on the integral differential, even with the same order.
eabTwDefObject X1(eabTwDef[BaseX,0]{zx});
eabTwDefObject K1(eabTwDef[BaseK,0]{k2});
eabDefDims[X1,K1,1,0];
let g0 = eabDefGen[X1,K1,1,0,0];
let g1 = eabDefGen[X1,K1,1,0,1];
let same = \v : EAbDefExt(X1,K1,1,0) => v;
assert same(add(g0,g1)) == add(g0,g1);

eabTwisted BaseFree[]{(1,0),(0,0)}{};
let t2 = eabTwHomEntry[BaseFree,BaseFree,1,0,0,1](two);
eabTwDefObject Free(eabTwDef[BaseFree,0]{t2,zero[EAbTwHom(BaseFree,BaseFree,1,0)],zero[EAbTwHom(BaseFree,BaseFree,1,0)]});
eabDefDims[X,Free,0,0];
eabDefDims[X,Free,1,0];

// At odd negative Hom degree the two differential terms have the same sign.
eabTwisted Signed[5]{(1,1),(0,0)}{};
let signedEdge = eabTwHomEntry[Signed,Signed,1,1,0,1](eabZTerm[[5],0,1]{0});
eabTwDefObject J(eabTwDef[Signed,1]{signedEdge,zero[EAbTwHom(Signed,Signed,1,0)]});
let reverse = eabDefSeries[J,J,-1,1]{(0,eabTwHomEntry[Signed,Signed,-1,1,1,0](eabZTerm[[5],0,1]{0}))};
let signedD = eabDefD(reverse);
assert signedD == eabDefMulT(eabDefId[J]);
assert eabDefCoeff[1](signedD) == eabTwHomId[Signed];
assert eabDefD(eabDefMulT(reverse)) == eabDefMulT(signedD);
assert eabDefD(signedD) == zero[EAbDefHom(J,J,1,1)];
assert eabDefMulT(eabDefClass(eabDefId[J])) == zero[EAbDefExt(J,J,0,1)];
assert eabDefCompose(reverse,signedD) == eabDefCompose(signedD,reverse);
show signedD;
