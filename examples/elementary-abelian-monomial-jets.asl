// Slot order b, c, e, a. The signed base differential is D(e)=6b.
eabTwisted K[]{(2,0),(1,0),(1,0),(0,0)}{(0,2,eabZTerm[[],0,6]{})};
eabTwMonomialBase Axes{0,0}{{2,0},{0,2}};
eabTwMonomialBase Full{0,0}{{2,0},{1,1},{0,2}};
eabTwMonomialBase Border21{0,0}{{2,1},{0,2}};
eabTwMonomialData[Axes];
eabTwMonomialProduct[Axes]{1,0}{1,0};
eabTwMonomialProduct[Axes]{1,0}{0,1};
let s = eabTwHomEntry[K,K,1,0,1,3](eabZTerm[[],0,1]{});
let t = eabTwHomEntry[K,K,1,0,0,1](eabZTerm[[],0,2]{});
let e = eabTwHomEntry[K,K,1,0,2,3](eabZTerm[[],0,1]{});
let cross = eabTwMultiDef[K,Axes]{({1,0},s),({0,1},t)};
let z = zero[EAbTwHom(K,K,1,0)];
assert eabTwMultiCoeff{2,0}(cross) == z;
let mix = eabTwMultiObstruction{1,1}(cross);
assert eabTwHomGet[0,3](mix) == eabZTerm[[],0,2]{};
assert eabTwMultiClass{1,1}(cross) == eabTwExtClass(mix);
eabTwMultiNext{1,1}(cross);
eabTwMultiModel RealAxes(cross);
eabTwDims[RealAxes,2,0];

// Both axes lift. The mixed direction (-2,3) lifts, while (-2,1) has order-three obstruction.
let sLine = eabTwMultiSpecialize[0,2]{1,0}(cross);
let tLine = eabTwMultiSpecialize[0,2]{0,1}(cross);
assert eabTwDefCoeff[3](eabTwDefLift(sLine)) == z;
assert eabTwDefCoeff[3](eabTwDefLift(tLine)) == z;
let goodLine = eabTwMultiSpecialize[0,1]{-2,3}(cross);
let badLine = eabTwMultiSpecialize[0,1]{-2,1}(cross);
assert eabTwDefCoeff[2](eabTwDefLift(goodLine)) == add(e,e);
assert eabTwHomGet[0,3](eabTwDefObstruction(badLine)) == eabZTerm[[],0,-4]{};
eabTwDefNext(badLine);

// The quadratic border becomes exact after the tangent coefficient is changed.
let highT = add(eabTwHomEntry[K,K,1,0,0,1](eabZTerm[[],0,6]{}),
                eabTwHomEntry[K,K,1,0,0,2](eabZTerm[[],0,1]{}));
let higher = eabTwMultiDef[K,Axes]{({1,0},s),({0,1},highT)};
assert eabTwMultiPrimitive{1,1}(higher) == e;
let full = eabTwMultiLift[Full]{1,1}(higher);
assert full == eabTwMultiExtend[Full]{1,1}(higher,neg(e));
assert eabTwMultiRestrict[Axes](full) == higher;
assert eabTwMultiCoeff{1,1}(full) == neg(e);
assert eabTwHomGet[0,3](eabTwMultiObstruction{1,2}(full)) == eabZTerm[[],0,-1]{};
assert eabTwMultiObstruction{2,1}(full) == zero[EAbTwHom(K,K,2,0)];
eabTwMultiNext{1,2}(full);
eabTwMultiNext{2,1}(full);
let next = eabTwMultiLift[Border21]{2,1}(full);
assert eabTwMultiCoeff{2,1}(next) == z;
eabTwMultiModel RealFull(full);
eabTwDims[RealFull,2,0];

// Independent sign characters are carried by the monomial layers of the ordinary model.
eabTwisted L[0,2]{(0,1)}{};
eabTwMonomialBase Signed{1,2}{{1,0},{0,1}};
let x = eabEulerZ[[0,2]]{1};
let y = eabEulerZ[[0,2]]{2};
let sx = eabTwHomEntry[L,L,1,1,0,0](x);
let sy = eabTwHomEntry[L,L,1,2,0,0](y);
let signed = eabTwMultiDef[L,Signed]{({1,0},sx),({0,1},sy)};
let makeJet = \p : EAbTwExt(L,L,1,1) => eabTwMultiDef[L,Signed]{({1,0},eabTwExtRep(p))};
let xClass = eabTwExtClass(sx);
assert eabTwMultiCoeff{1,0}(makeJet(xClass)) == eabTwExtRep(xClass);
assert eabTwDefCoeff[1](eabTwMultiSpecialize[2,1]{0,-1}(signed)) == neg(sy);
assert eabTwMultiObstruction{1,1}(signed) == add(eabTwHomCompose(sx,sy),eabTwHomCompose(sy,sx));
eabTwMultiModel RealSigned(signed);
let d0 = eabTwD(eabTwEmbed[RealSigned,0,1,2](eabZTerm[[0,2],0,1]{0,0}));
assert eabTwComponent[0](d0) == x;
assert eabTwComponent[1](d0) == y;
show signed;

// The one-parameter and constant bases use the same shape rules.
eabTwMonomialBase Line{0}{{2}};
let oneParameter = eabTwMultiDef[K,Line]{({1},s)};
assert eabTwMultiSpecialize[0,2]{2}(oneParameter) == eabTwDef[K,0]{add(s,s),z};
eabTwMonomialBase Point{}{{}};
let constant = eabTwMultiDef[K,Point]{};
betti EAbTwMultiDef(K,Point);
assert eabTwMultiSpecialize[0,2]{}(constant) == eabTwDef[K,0]{z,z};
