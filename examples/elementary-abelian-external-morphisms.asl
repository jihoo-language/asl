// Odd, nonclosed endomorphisms on two different labeled axes.
let unitLeft = eabZTerm[[7],0,1]{0};
let unitRight = eabZTerm[[2],0,1]{0};
let leftLine = eabEulerZ[[7]]{1};
let rightLine = eabEulerZ[[2]]{1};
eabTwisted LeftCx[7]{(1,0),(1,1)}{(0,1,leftLine)};
eabTwisted RightCx[2]{(0,0),(0,1)}{(0,1,rightLine)};
eabTwExternal PairCx(LeftCx,RightCx);
eabTwExternal SwapCx(RightCx,LeftCx);
let f = eabTwHomEntry[LeftCx,LeftCx,1,0,0,0](eabZTerm[[7],0,2]{1});
let g = eabTwHomEntry[RightCx,RightCx,1,0,0,0](eabZTerm[[2],0,3]{1});
let fg = eabTwHomExternal[PairCx,PairCx](f,g);
assert eabTwHomGet[0,0](fg) == eabZTerm[[2,7],0,6]{1,1};
assert eabTwHomGet[0,0](eabTwHomD(f)) == eabZTerm[[7],0,-4]{2};
assert eabTwHomGet[0,0](eabTwHomD(g)) == eabZTerm[[2],0,6]{2};
assert eabTwHomD(fg) == add(
    eabTwHomExternal[PairCx,PairCx](eabTwHomD(f),g),
    neg(eabTwHomExternal[PairCx,PairCx](f,eabTwHomD(g))));
assert eabTwHomExternal[PairCx,PairCx](eabTwHomId[LeftCx],eabTwHomId[RightCx]) == eabTwHomId[PairCx];

let x = eabTwEmbed[LeftCx,1,0,0](unitLeft);
let y = eabTwEmbed[RightCx,0,0,0](unitRight);
assert eabTwHomAct(fg,eabTwCross[PairCx](x,y)) == neg(
    eabTwCross[PairCx](eabTwHomAct(f,x),eabTwHomAct(g,y)));

let braid = eabTwHomBraid[PairCx,SwapCx];
let unbraid = eabTwHomBraid[SwapCx,PairCx];
assert eabTwHomGet[2,1](braid) == eabZTerm[[2,7],0,1]{0,0};
assert eabTwHomD(braid) == zero[EAbTwHom(PairCx,SwapCx,1,0)];
assert eabTwHomCompose(braid,unbraid) == eabTwHomId[PairCx];
assert eabTwHomCompose(fg,braid) == neg(
    eabTwHomCompose(braid,eabTwHomExternal[SwapCx,SwapCx](g,f)));
show fg;

// A rectangular tensor whose second factor has degree -1 and character 1.
eabTwisted ShiftSource[2]{(1,1)}{};
eabTwisted ShiftTarget[2]{(0,0)}{};
eabTwExternal ShiftPairSource(LeftCx,ShiftSource);
eabTwExternal ShiftPairTarget(LeftCx,ShiftTarget);
let dropDegree = eabTwHomEntry[ShiftSource,ShiftTarget,-1,1,0,0](unitRight);
let negativeMap = eabTwHomExternal[ShiftPairSource,ShiftPairTarget](eabTwHomId[LeftCx],dropDegree);
assert eabTwHomGet[0,0](negativeMap) == eabZTerm[[2,7],0,-1]{0,0};
assert eabTwHomD(negativeMap) == zero[EAbTwHom(ShiftPairSource,ShiftPairTarget,0,1)];
show negativeMap;
let shiftedOdd = eabTwHomExternal[ShiftPairSource,ShiftPairTarget](f,dropDegree);
assert eabTwHomGet[0,0](shiftedOdd) == eabZTerm[[2,7],0,-2]{0,1};

// All four factors are named, and the outer objects have two possible paths around the pentagon.
eabTwisted ThirdCx[11]{(1,0)}{};
eabTwisted FourthCx[5]{(1,0)}{};
eabTwExternal PairRT(RightCx,ThirdCx);
eabTwExternal PairTF(ThirdCx,FourthCx);
eabTwExternal BracketL(PairCx,ThirdCx);
eabTwExternal BracketR(LeftCx,PairRT);
eabTwExternal RightFourL(PairRT,FourthCx);
eabTwExternal RightFourR(RightCx,PairTF);
eabTwExternal OuterStart(BracketL,FourthCx);
eabTwExternal OuterMid(PairCx,PairTF);
eabTwExternal OuterEnd(LeftCx,RightFourR);
eabTwExternal OuterLongOne(BracketR,FourthCx);
eabTwExternal OuterLongTwo(LeftCx,RightFourL);
let associate = eabTwHomAssociate[BracketL,BracketR];
assert eabTwHomCompose(associate,eabTwHomAssociateInverse[BracketR,BracketL]) == eabTwHomId[BracketL];
let shortPath = eabTwHomCompose(eabTwHomAssociate[OuterStart,OuterMid],eabTwHomAssociate[OuterMid,OuterEnd]);
let firstPath = eabTwHomExternal[OuterStart,OuterLongOne](associate,eabTwHomId[FourthCx]);
let secondPath = eabTwHomAssociate[OuterLongOne,OuterLongTwo];
let thirdPath = eabTwHomExternal[OuterLongTwo,OuterEnd](
    eabTwHomId[LeftCx],eabTwHomAssociate[RightFourL,RightFourR]);
assert shortPath == eabTwHomCompose(eabTwHomCompose(firstPath,secondPath),thirdPath);
show shortPath;

// The first hexagon interchanges LeftCx with the product of RightCx and ThirdCx.
eabTwExternal PairLT(LeftCx,ThirdCx);
eabTwExternal PairTL(ThirdCx,LeftCx);
eabTwExternal PairTR(ThirdCx,RightCx);
eabTwExternal HexOneEnd(PairRT,LeftCx);
eabTwExternal HexOneTwo(SwapCx,ThirdCx);
eabTwExternal HexOneThree(RightCx,PairLT);
eabTwExternal HexOneFour(RightCx,PairTL);
let oneA = eabTwHomAssociateInverse[BracketR,BracketL];
let oneB = eabTwHomExternal[BracketL,HexOneTwo](braid,eabTwHomId[ThirdCx]);
let oneC = eabTwHomAssociate[HexOneTwo,HexOneThree];
let oneD = eabTwHomExternal[HexOneThree,HexOneFour](eabTwHomId[RightCx],eabTwHomBraid[PairLT,PairTL]);
let oneE = eabTwHomAssociateInverse[HexOneFour,HexOneEnd];
let aroundOne = eabTwHomCompose(eabTwHomCompose(oneA,oneB),eabTwHomCompose(oneC,eabTwHomCompose(oneD,oneE)));
assert aroundOne == eabTwHomBraid[BracketR,HexOneEnd];
assert eabTwHomGet[0,0](aroundOne) == eabZTerm[[2,7,11],0,-1]{0,0,0};
show aroundOne;

// The other hexagon interchanges the first product with ThirdCx.
eabTwExternal HexTwoEnd(ThirdCx,PairCx);
eabTwExternal HexTwoTwo(LeftCx,PairTR);
eabTwExternal HexTwoThree(PairLT,RightCx);
eabTwExternal HexTwoFour(PairTL,RightCx);
let twoA = eabTwHomExternal[BracketR,HexTwoTwo](eabTwHomId[LeftCx],eabTwHomBraid[PairRT,PairTR]);
let twoB = eabTwHomAssociateInverse[HexTwoTwo,HexTwoThree];
let twoC = eabTwHomExternal[HexTwoThree,HexTwoFour](eabTwHomBraid[PairLT,PairTL],eabTwHomId[RightCx]);
let twoD = eabTwHomAssociate[HexTwoFour,HexTwoEnd];
let aroundTwo = eabTwHomCompose(eabTwHomCompose(associate,twoA),eabTwHomCompose(twoB,eabTwHomCompose(twoC,twoD)));
assert aroundTwo == eabTwHomBraid[BracketL,HexTwoEnd];
assert eabTwHomGet[0,0](aroundTwo) == eabZTerm[[2,7,11],0,-1]{0,0,0};
show aroundTwo;

// A nonzero odd interchange gives a negative coefficient in a square of actual maps.
eabTwisted ThreeLeft[]{(0,0),(1,0),(2,0)}{};
eabTwisted ThreeRight[3]{(0,0),(1,0),(2,0)}{};
eabTwExternal ThreeBoth(ThreeLeft,ThreeRight);
let u = eabZTerm[[],0,1]{};
let v = eabZTerm[[3],0,1]{0};
let f0 = eabTwHomEntry[ThreeLeft,ThreeLeft,1,0,1,0](u);
let f1 = eabTwHomEntry[ThreeLeft,ThreeLeft,1,0,2,1](u);
let g0 = eabTwHomEntry[ThreeRight,ThreeRight,1,0,1,0](v);
let g1 = eabTwHomEntry[ThreeRight,ThreeRight,1,0,2,1](v);
let crossed = eabTwHomCompose(
    eabTwHomExternal[ThreeBoth,ThreeBoth](f0,g0),
    eabTwHomExternal[ThreeBoth,ThreeBoth](f1,g1));
assert crossed == neg(eabTwHomExternal[ThreeBoth,ThreeBoth](
    eabTwHomCompose(f0,f1),eabTwHomCompose(g0,g1)));
assert eabTwHomGet[8,0](crossed) == neg(v);
show crossed;
