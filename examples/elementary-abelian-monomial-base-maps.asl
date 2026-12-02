eabTwMonomialBase Square{0,0}{{1,1}};
let x = eabTwBaseVar[Square,0];
let y = eabTwBaseVar[Square,1];
let doubled = eabTwBaseMap[Square,Square](add(x,x),y);
assert eabTwBaseSubstitute(doubled,eabTwBaseMul(x,y)) == eabTwBaseTerm[Square,2]{1,1};
eabTwBaseData(doubled);

eabTwMonomialBase Line{0}{{1}};
let include = eabTwBaseMap[Line,Square](x);
let project = eabTwBaseMap[Square,Line](eabTwBaseVar[Line,0],zero[EAbTwBasePoly(Line,0)]);
eabTwBaseData(include);
eabTwBaseData(project);
assert eabTwBaseCompose(include,project) == eabTwBaseId[Line];

// Every monomial through total degree three survives in this base.
eabTwMonomialBase Cubic{0,0}{{3,0},{2,1},{1,2},{0,3}};
let cx = eabTwBaseVar[Cubic,0];
let cy = eabTwBaseVar[Cubic,1];
let x2 = eabTwBaseMul(cx,cx);
let y2 = eabTwBaseMul(cy,cy);
space Select { identity, shear };
let choose = tab Select -> EAbTwBasePoly(Cubic,0) { identity => cx, shear => add(cx,y2) };
let make = \p : Select => eabTwBaseMap[Cubic,Cubic](choose(p),cy);
let F = make(Select.shear);
let G = eabTwBaseMap[Cubic,Cubic](cx,add(cy,x2));
let afterG = \p : Select => eabTwBaseCompose(make(p),G);
let GF = afterG(Select.shear);
assert afterG(Select.identity) == G;
let FG = eabTwBaseCompose(G,F);
let mixed = eabTwBaseTerm[Cubic,2]{2,1};
assert eabTwBaseGet[0](GF) == add(add(cx,y2),mixed);
assert eabTwBaseGet[0](FG) == add(cx,y2);
let inv = eabTwBaseInverse(GF);
assert eabTwBaseCompose(GF,inv) == eabTwBaseId[Cubic];
assert eabTwBaseCompose(inv,GF) == eabTwBaseId[Cubic];
show eabTwBaseGet[0](GF);

eabTwisted K[]{(1,0),(0,0)}{};
let edge = eabTwHomEntry[K,K,1,0,0,1](eabZTerm[[],0,1]{});
let old = eabTwMultiDef[K,Cubic]{({1,0},edge)};
let new = eabTwMultiBaseChange(GF,old);
assert eabTwMultiCoeff{2,1}(new) == add(edge,edge);
assert eabTwMultiCoeff{2,1}(eabTwMultiBaseChange(FG,old)) == zero[EAbTwHom(K,K,1,0)];
assert eabTwMultiBaseChange(inv,new) == old;

// The sign character survives the signed substitution, including the actual primitive.
eabTwMonomialBase Odd{1}{{1}};
eabTwMonomialBase OddTarget{1}{{1}};
eabTwisted Sign[7]{(0,0)}{};
let primitive = eabTwHomEntry[Sign,Sign,0,1,0,0](eabZTerm[[7],1,1]{0});
let exact = eabTwHomD(primitive);
let oddJet = eabTwMultiDef[Sign,Odd]{({1},exact)};
let negative = eabTwBaseMap[Odd,OddTarget](eabTwBaseTerm[OddTarget,-2]{1});
let signedJet = eabTwMultiBaseChange(negative,oddJet);
let negativePrimitive = neg(add(primitive,primitive));
assert eabTwMultiCoeff{1}(signedJet) == eabTwHomD(negativePrimitive);
assert eabTwHomGet[0,0](eabTwMultiCoeff{1}(signedJet)) == eabZTerm[[7],1,-4]{1};
show eabTwMultiCoeff{1}(signedJet);

eabTwMonomialBase Scalars{}{{}};
eabTwMonomialBase Dead{0}{{0}};
let scalarMap = eabTwBaseMap[Scalars,Dead]();
let scalarInv = eabTwBaseInverse(scalarMap);
assert eabTwBaseCompose(scalarMap,scalarInv) == eabTwBaseId[Scalars];
assert eabTwBaseGet[0](scalarInv) == zero[EAbTwBasePoly(Scalars,0)];
assert eabTwBaseVar[Dead,0] == zero[EAbTwBasePoly(Dead,0)];
assert eabTwBaseSubstitute(scalarMap,eabTwBaseTerm[Scalars,-7]{}) == eabTwBaseTerm[Dead,-7]{0};
