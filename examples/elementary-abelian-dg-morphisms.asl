let one = eabZTerm[[],0,1]{};
let two = add(one,one);
let three = add(one,two);
let six = add(three,three);
eabTwisted KSix[]{(1,0),(0,0)}{(0,1,six)};
eabTwisted KFour[]{(1,0),(0,0)}{(0,1,add(two,two))};
eabTwExtDims[KSix,KFour,-1,0];
eabTwExtDims[KSix,KFour,0,0];
eabTwExtDims[KSix,KFour,1,0];
eabTwExtDims[KSix,KFour,2,0];

// The slot 0 to slot 1 map is the degree-minus-one homotopy of six times the identity.
let unit = eabTwHomId[KSix];
let twice = add(unit,unit);
let thrice = add(twice,unit);
let sixfold = add(thrice,thrice);
let sixNull = eabTwHomEntry[KSix,KSix,-1,0,1,0](one);
assert eabTwHomGet[1,0](sixNull) == one;
assert eabTwHomD(sixNull) == sixfold;
assert eabTwHomD(sixfold) == zero[EAbTwHom(KSix,KSix,1,0)];
assert eabTwHomPrimitive(sixfold) == sixNull;
assert eabTwExtClass(sixfold) == zero[EAbTwExt(KSix,KSix,0,0)];
assert eabTwHomAct(sixNull,eabTwEmbed[KSix,1,0,0](one)) == eabTwEmbed[KSix,0,0,1](one);
show sixNull;

// The nonzero degree-one class acts trivially on the only nonzero ordinary group.
let degreeOne = eabTwExtGen[KSix,KSix,1,0,0];
assert eabTwExtClass(eabTwExtRep(degreeOne)) == degreeOne;
assert eabTwExtCompose(eabTwExtClass(unit),degreeOne) == degreeOne;
assert eabTwExtCompose(degreeOne,eabTwExtClass(unit)) == degreeOne;
let kClass = eabTwGen[KSix,1,0,0];
assert eabTwExtAct(eabTwExtClass(unit),kClass) == kClass;
assert eabTwExtAct(degreeOne,kClass) == zero[EAbTwH(KSix,2,0)];
show degreeOne;

// Rectangular composition uses the intermediate slot and applies f first.
eabTwisted U[]{(0,0)}{};
eabTwisted V[]{(0,0),(0,0)}{};
eabTwisted W[]{(0,0)}{};
let f = eabTwHomEntry[U,V,0,0,1,0](two);
let g = eabTwHomEntry[V,W,0,0,0,1](three);
let composed = eabTwHomCompose(f,g);
assert eabTwHomGet[0,0](composed) == six;
assert eabTwHomGet[0,0](f) == zero[EAbCochain([],0,0)];
show composed;

// The two nonzero-character cups give a nonzero untwisted map.
eabTwisted Line[5]{(0,0)}{};
let line = eabEulerZ[[5]]{1};
let twistMap = eabTwHomEntry[Line,Line,1,1,0,0](line);
let square = eabTwHomCompose(twistMap,twistMap);
assert eabTwHomGet[0,0](square) == eabEulerZ[[5]]{1,1};
assert eabTwExtCompose(eabTwExtClass(twistMap),eabTwExtClass(twistMap)) == eabTwExtClass(square);
assert eabTwHomAct(twistMap,eabTwEmbed[Line,0,0,0](eabZTerm[[5],0,1]{0})) == eabTwEmbed[Line,1,1,0](line);
assert eabTwExtAct(eabTwExtClass(twistMap),eabTwGen[Line,1,1,0]) == eabTwGen[Line,2,0,0];
show square;

// Two Smith coordinates give a finite function domain in mixed-radix order.
eabTwisted Split[]{(1,0),(1,0),(0,0),(0,0)}{(0,2,two),(1,3,six)};
let identity = \x : EAbTwExt(U,Split,1,0) => x;
let low = eabTwExtGen[U,Split,1,0,0];
let high = eabTwExtGen[U,Split,1,0,1];
assert identity(high) == high;
assert identity(add(low,high)) == add(low,high);
assert identity(add(low,add(high,high))) == add(low,add(high,high));
