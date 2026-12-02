// Slots b,x,e,a,d,c, with D(e)=6b and D(c)=d. Cancel (d,c).
let one = eabZTerm[[],0,1]{};
let two = eabZTerm[[],0,2]{};
let three = eabZTerm[[],0,3]{};
let five = eabZTerm[[],0,5]{};
let six = eabZTerm[[],0,6]{};
eabTwisted K[]{(2,0),(1,0),(1,0),(0,0),(1,0),(0,0)}{(0,2,six),(4,5,one)};
eabTwMorse R(K){(4,5)};
let shared = add(eabTwHomEntry[K,K,1,0,0,4](neg(six)),add(
    eabTwHomEntry[K,K,1,0,1,3](one),add(
    eabTwHomEntry[K,K,1,0,2,5](one),eabTwHomEntry[K,K,1,0,4,3](one))));
let twice = eabTwHomEntry[K,K,1,0,0,1](two);
let blocked = eabTwDef[K,0]{add(shared,twice)};
let reduced = eabTwDefTransfer[R](blocked);
let before = eabTwDefObstruction(blocked);
let after = eabTwDefObstruction(reduced);
assert eabTwHomGet[0,3](before) == eabZTerm[[],0,-4]{};
assert eabTwHomGet[0,3](after) == two;
let projected = eabTwHomCompose(eabTwHomCompose(eabTwMorseI[R],before),eabTwMorseP[R]);
let w = eabTwDefTransferCorrection[R](blocked);
assert w == eabTwHomEntry[R,R,1,0,2,3](neg(one));
assert eabTwHomGet[0,3](eabTwHomD(w)) == neg(six);
assert add(eabTwHomD(w),after) == projected;
assert eabTwDefClass(reduced) == eabTwExtClass(projected);
eabTwDefTransferCompare[R](blocked);

// Replace 2b by 6b and choose the nonzero source next coefficient a2(x)=b.
let good = eabTwDef[K,0]{add(shared,eabTwHomEntry[K,K,1,0,0,1](six))};
let zeroOne = zero[EAbTwHom(K,K,1,0)];
assert eabTwDefObstruction(good) == zero[EAbTwHom(K,K,2,0)];
assert eabTwHomGet[0,3](eabTwDefObstruction(eabTwDefTransfer[R](good))) == six;
assert eabTwDefTransferNext[R](good,zeroOne) == w;
let chosen = eabTwHomEntry[K,K,1,0,0,1](one);
let next = eabTwDefTransferNext[R](good,chosen);
assert next == add(w,eabTwHomEntry[R,R,1,0,0,1](one));
assert eabTwDefCoeff[2](eabTwDefTransfer[R](eabTwDefExtend(good,chosen))) == next;
assert eabTwDefExtend(eabTwDefTransfer[R](good),next) == eabTwDefTransfer[R](eabTwDefExtend(good,chosen));
eabTwDefTransferCompare[R](good);

// Two split unit pairs produce a cubic coefficient and signed maps.
eabTwisted Cubic[]{(1,0),(1,0),(1,0),(0,0),(0,0),(0,0)}{(1,4,one),(2,5,one)};
eabTwMorse Small(Cubic){(1,4),(2,5)};
let a1 = add(eabTwHomEntry[Cubic,Cubic,1,0,0,4](two),add(
    eabTwHomEntry[Cubic,Cubic,1,0,1,5](three),eabTwHomEntry[Cubic,Cubic,1,0,2,3](five)));
let z = zero[EAbTwHom(Cubic,Cubic,1,0)];
let fourth = eabTwDef[Cubic,0]{a1,z,z,z};
let cubic = eabTwDefTransfer[Small](fourth);
let rz = zero[EAbTwHom(Small,Small,1,0)];
assert eabTwDefCoeff[1](cubic) == rz;
assert eabTwDefCoeff[2](cubic) == rz;
assert eabTwDefCoeff[3](cubic) == eabTwHomEntry[Small,Small,1,0,0,1](eabZTerm[[],0,30]{});
assert eabTwDefCoeff[3](cubic) == eabTwMorseTransfer[Small,Small,Small,Small](a1,a1,a1);
assert eabTwDefCoeff[4](cubic) == rz;
assert eabTwDefTransferI[Small,0](fourth) == eabTwMorseI[Small];
assert eabTwDefTransferP[Small,0](fourth) == eabTwMorseP[Small];
assert eabTwDefTransferH[Small,0](fourth) == eabTwMorseH[Small];
assert eabTwHomGet[5,1](eabTwDefTransferI[Small,1](fourth)) == neg(five);
assert eabTwHomGet[4,1](eabTwDefTransferI[Small,2](fourth)) == eabZTerm[[],0,15]{};
assert eabTwHomGet[4,2](eabTwDefTransferH[Small,1](fourth)) == neg(three);
assert eabTwHomGet[0,1](eabTwDefTransferP[Small,1](fourth)) == neg(two);
assert eabTwHomGet[0,2](eabTwDefTransferP[Small,2](fourth)) == six;
eabTwDefModel CubicSource(fourth);
eabTwDefModel CubicTarget(cubic);
eabTwDims[CubicSource,1,0];
eabTwDims[CubicTarget,1,0];
show cubic;
eabTwMorse CubicNested(Small){};
let nested = eabTwDefTransfer[CubicNested](eabTwDefTransfer[Small](fourth));
assert eabTwDefCoeff[3](nested) == eabTwHomEntry[CubicNested,CubicNested,1,0,0,1](eabZTerm[[],0,30]{});

// The character is retained at order zero. Odd map coefficients carry it.
eabTwisted Local[5]{(0,1)}{};
eabTwMorse LocalSmall(Local){};
let a0 = eabTwDef[Local,1]{};
assert eabTwDefTransfer[LocalSmall](a0) == eabTwDef[LocalSmall,1]{};
let odd = eabTwHomEntry[Local,Local,1,1,0,0](eabEulerZ[[5]]{1});
let local = eabTwDef[Local,1]{odd};
let reduceLocal = \p : EAbTwExt(Local,Local,1,1) =>
    eabTwDefTransfer[LocalSmall](eabTwDef[Local,1]{eabTwExtRep(p)});
let localClass = eabTwExtClass(odd);
let localRepresentative = eabTwDef[Local,1]{eabTwExtRep(localClass)};
assert reduceLocal(localClass) == eabTwDefTransfer[LocalSmall](localRepresentative);
assert reduceLocal(zero[EAbTwExt(Local,Local,1,1)]) ==
    eabTwDef[LocalSmall,1]{zero[EAbTwHom(LocalSmall,LocalSmall,1,1)]};
assert eabTwDefTransferH[LocalSmall,1](local) == zero[EAbTwHom(Local,Local,-1,1)];
assert eabTwDefObstruction(eabTwDefTransfer[LocalSmall](local)) ==
    eabTwHomEntry[LocalSmall,LocalSmall,2,0,0,0](eabEulerZ[[5]]{1,1});
eabTwDefTransferCompare[LocalSmall](local);

// A named Stage61 contraction is also available at the same first-class type.
eabTwPerturb Again[AgainSource](Small,a1,3);
let direct = eabTwHomEntry[AgainSource,AgainSource,1,0,0,3](one);
let aroundAgain = eabTwDef[AgainSource,0]{direct};
let again = eabTwDefTransfer[Again](aroundAgain);
assert eabTwDefCoeff[1](again) == eabTwHomEntry[Again,Again,1,0,0,1](one);
assert eabTwDefTransferI[Again,0](aroundAgain) == eabTwPerturbI[Again];
eabTwDims[Again,1,0];

// A nonzero formal character can also produce a nonzero signed cubic transfer.
let e1 = eabEulerZ[[0,1,2]]{1};
let e2 = eabEulerZ[[0,1,2]]{2};
let e4 = eabEulerZ[[0,1,2]]{4};
let unit = eabZTerm[[0,1,2],0,1]{0,0,0};
eabTwisted SignedK[0,1,2]{(0,6),(1,6),(2,5),(2,0),(0,6),(1,5)}{(1,4,unit),(2,5,unit)};
eabTwMorse SignedR(SignedK){(1,4),(2,5)};
let aOdd = add(eabTwHomEntry[SignedK,SignedK,1,1,0,4](e1),add(
    eabTwHomEntry[SignedK,SignedK,1,1,1,5](e2),eabTwHomEntry[SignedK,SignedK,1,1,2,3](e4)));
let aEvenZero = zero[EAbTwHom(SignedK,SignedK,1,0)];
let aOddZero = zero[EAbTwHom(SignedK,SignedK,1,1)];
let fourthTwisted = eabTwDef[SignedK,1]{aOdd,aEvenZero,aOddZero,aEvenZero};
let signed = eabTwDefCoeff[3](eabTwDefTransfer[SignedR](fourthTwisted));
assert signed == eabTwMorseTransfer[SignedR,SignedR,SignedR,SignedR](aOdd,aOdd,aOdd);
assert eabTwHomGet[0,1](signed) == eabZTerm[[0,1,2],7,-1]{1,1,1};
show signed;
