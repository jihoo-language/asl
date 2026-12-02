// K has two unit pairs and two critical slots. Only the third term transfers.
let one = eabZTerm[[],0,1]{};
let two = eabZTerm[[],0,2]{};
let three = eabZTerm[[],0,3]{};
let five = eabZTerm[[],0,5]{};
let thirty = eabZTerm[[],0,30]{};
eabTwisted NilK[]{(1,0),(1,0),(1,0),(0,0),(0,0),(0,0)}{(1,4,one),(2,5,one)};
eabTwMorse NilR(NilK){(1,4),(2,5)};
let delta = add(eabTwHomEntry[NilK,NilK,1,0,0,4](two),add(
    eabTwHomEntry[NilK,NilK,1,0,1,5](three),eabTwHomEntry[NilK,NilK,1,0,2,3](five)));
let hdelta = eabTwHomCompose(delta,eabTwMorseH[NilR]);
let p = eabTwMorseP[NilR];
let i = eabTwMorseI[NilR];
let firstPower = eabTwHomCompose(i,hdelta);
let noCorrection = zero[EAbTwHom(NilR,NilR,1,0)];
assert eabTwHomCompose(eabTwHomCompose(i,delta),p) == noCorrection;
assert eabTwHomCompose(eabTwHomCompose(firstPower,delta),p) == noCorrection;
assert eabTwHomCompose(eabTwHomCompose(eabTwHomCompose(firstPower,hdelta),delta),p)
    == eabTwHomEntry[NilR,NilR,1,0,0,1](thirty);
eabTwPerturb NilNext[NilSource](NilR,delta,3);
eabTwPerturbData[NilNext];
eabTwDims[NilNext,1,0];
assert eabTwHomGet[0,1](eabTwPerturbEpsilon[NilNext]) == thirty;
assert eabTwHomD(eabTwPerturbI[NilNext]) == zero[EAbTwHom(NilNext,NilSource,1,0)];
assert eabTwHomD(eabTwPerturbP[NilNext]) == zero[EAbTwHom(NilSource,NilNext,1,0)];
assert eabTwHomCompose(eabTwPerturbI[NilNext],eabTwPerturbP[NilNext]) == eabTwHomId[NilNext];
assert add(eabTwHomCompose(eabTwPerturbP[NilNext],eabTwPerturbI[NilNext]),eabTwHomD(eabTwPerturbH[NilNext]))
    == eabTwHomId[NilSource];

// The sign of the old unit changes. Hδ is nonnilpotent and U is an involution.
eabTwisted InvK[]{(1,0),(1,0),(0,0),(0,0)}{(0,2,three),(1,3,one)};
eabTwMorse InvR(InvK){(1,3)};
let change = add(eabTwHomEntry[InvK,InvK,1,0,0,3](two),add(
    eabTwHomEntry[InvK,InvK,1,0,1,2](five),eabTwHomEntry[InvK,InvK,1,0,1,3](neg(two))));
let u = add(eabTwHomId[InvK],add(
    eabTwHomEntry[InvK,InvK,0,0,3,2](five),eabTwHomEntry[InvK,InvK,0,0,3,3](neg(two))));
eabTwPerturbInverse InvNext[InvSource](InvR,change,u);
eabTwPerturbData[InvNext];
eabTwDims[InvNext,1,0];
assert eabTwPerturbU[InvNext] == u;
assert eabTwPerturbT[InvNext] == eabTwHomCompose(u,change);
assert eabTwHomGet[3,1](eabTwPerturbI[InvNext]) == five;
assert eabTwHomGet[3,1](eabTwPerturbH[InvNext]) == neg(one);
assert eabTwHomGet[0,1](eabTwPerturbP[InvNext]) == two;
assert eabTwHomGet[0,1](eabTwPerturbEpsilon[InvNext]) == eabZTerm[[],0,10]{};

// Reuse the already perturbed contraction and change its pivot back to +1.
let again = eabTwHomEntry[InvSource,InvSource,1,0,1,3](two);
let uAgain = add(eabTwHomId[InvSource],eabTwHomEntry[InvSource,InvSource,0,0,3,3](neg(two)));
eabTwPerturbInverse Iterated[IterSource](InvNext,again,uAgain);
eabTwDims[Iterated,1,0];
assert eabTwComponent[0](eabTwD(eabTwEmbed[Iterated,0,0,1](one))) == eabZTerm[[],0,-7]{};
let onClass = \x : EAbTwH(Iterated,1,0) => eabTwExtAct(eabTwExtClass(eabTwPerturbI[Iterated]),x);
let back = \x : EAbTwH(IterSource,1,0) => eabTwExtAct(eabTwExtClass(eabTwPerturbP[Iterated]),x);
let generator = eabTwGen[Iterated,1,0,0];
assert back(onClass(generator)) == generator;

// These two degree-one Euler cochains anticommute. Perturbation cups in path order.
let lineOne = eabEulerZ[[0,1]]{1};
let lineTwo = eabEulerZ[[0,1]]{2};
let unit = eabZTerm[[0,1],0,1]{0,0};
eabTwisted SignedK[0,1]{(0,2),(1,0),(0,0),(1,1)}{(1,2,unit)};
eabTwMorse SignedR(SignedK){(1,2)};
let signedChange = add(eabTwHomEntry[SignedK,SignedK,1,0,0,2](lineTwo),
    eabTwHomEntry[SignedK,SignedK,1,0,1,3](lineOne));
eabTwPerturb SignedNext[SignedSource](SignedR,signedChange,2);
let result = eabTwHomGet[0,1](eabTwPerturbEpsilon[SignedNext]);
assert result == neg(eabEulerZ[[0,1]]{2,1});
assert result == eabEulerZ[[0,1]]{1,2};
show result;
