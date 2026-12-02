// The previous tail changes the next obstruction by any multiple of six.
let six = eabZTerm[[],0,6]{};
let two = eabZTerm[[],0,2]{};
eabTwisted Weighted[]{(1,0),(0,0),(0,0)}{(0,1,six),(0,2,two)};
eabTwFiltration Integral(Weighted){0,1,2};
let h = eabZClass(eabZTerm[[],0,1]{});
let h3 = eabHScale[3](h);
eabTwObstruction[Integral,0](h);
eabTwObstruction[Integral,0](h3);
let closed = eabTwObstructionLift[Integral,0](h3);
assert eabTwSliceD(closed) == zero[EAbTwSliceCochain(Integral,0,1,0)];
assert eabTwSliceComponent[1](closed) == eabZTerm[[],0,-1]{};
assert eabZClass(eabTwSliceComponent[2](closed)) == h3;
assert eabTwTopSurvives[Integral,0](h) == S.lo;
assert eabTwTopSurvives[Integral,0](h3) == S.hi;
eabTwTopProfile[Integral,0,0];
eabTwDims[Weighted,1,0];

// The last step of the three-dimensional Euler cube sends four to a nonzero
// order-two class. Eight closes with coefficient one in the bottom slot.
let x = eabEulerZ[[0,1,2]]{1};
let y = eabEulerZ[[0,1,2]]{2};
let z = eabEulerZ[[0,1,2]]{4};
eabTwisted Cube[0,1,2]{(0,0),(0,1),(0,2),(0,3),(0,4),(0,5),(0,6),(0,7)}{
  (0,1,x),(0,2,y),(0,4,z),(1,3,y),(1,5,z),(2,3,x),
  (2,6,z),(3,7,z),(4,5,x),(4,6,y),(5,7,y),(6,7,x)
};
eabTwFiltration Cubic(Cube){0,1,1,2,1,2,2,3};
let cubeUnit = eabZClass(eabZTerm[[0,1,2],0,1]{0,0,0});
let four = eabHScale[4](cubeUnit);
let eight = eabHScale[8](cubeUnit);
eabTwObstruction[Cubic,0](eabHScale[2](cubeUnit));
eabTwObstruction[Cubic,0](four);
eabTwObstruction[Cubic,0](eight);
let cubical = eabTwObstructionLift[Cubic,0](eight);
assert eabTwSliceD(cubical) == zero[EAbTwSliceCochain(Cubic,0,1,7)];
assert eabTwSliceComponent[0](cubical) == eabZTerm[[0,1,2],7,1]{0,0,0};
assert eabZClass(eabTwSliceComponent[7](cubical)) == eight;

// A positive-degree order-two class maps to an actual local torsion class.
let line = eabEulerZ[[5]]{1};
let signClass = eabZClass(line);
eabTwisted Local[5]{(0,1),(0,0)}{(0,1,line)};
eabTwFiltration LocalF(Local){0,1};
eabTwObstruction[LocalF,0](signClass);

// Every class in this two-point domain has a closing lift in the split case.
eabTwisted Split[5]{(0,1),(0,0)}{};
eabTwFiltration SplitF(Split){0,1};
let closeSign = \a : EAbH([5],1,1) => eabTwObstructionLift[SplitF,0](a);
assert eabTwSliceD(closeSign(signClass)) == zero[EAbTwSliceCochain(SplitF,0,2,1)];
assert eabZClass(eabTwSliceComponent[1](closeSign(signClass))) == signClass;
assert closeSign(zero[EAbH([5],1,1)]) == zero[EAbTwSliceCochain(SplitF,0,1,1)];
