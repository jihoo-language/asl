// Slots 0,1,2 are A,B,C and slots 3,4,5 are x,y,z.
let one = eabZTerm[[],0,1]{};
let two = eabZTerm[[],0,2]{};
let three = eabZTerm[[],0,3]{};
let five = eabZTerm[[],0,5]{};
eabTwisted ScalarSource[]{(1,0),(1,0),(1,0),(0,0),(0,0),(0,0)}{
    (0,4,two),(1,4,one),(1,5,three),(2,3,five),(2,5,one)
};
eabTwMorse ScalarMorse(ScalarSource){(1,4),(2,5)};
eabTwMorseData[ScalarMorse];
eabTwDims[ScalarMorse,1,0];
let i = eabTwMorseI[ScalarMorse];
let p = eabTwMorseP[ScalarMorse];
let h = eabTwMorseH[ScalarMorse];
assert eabTwHomD(i) == zero[EAbTwHom(ScalarMorse,ScalarSource,1,0)];
assert eabTwHomD(p) == zero[EAbTwHom(ScalarSource,ScalarMorse,1,0)];
assert eabTwHomCompose(i,p) == eabTwHomId[ScalarMorse];
assert add(eabTwHomCompose(p,i),eabTwHomD(h)) == eabTwHomId[ScalarSource];
assert eabTwHomCompose(h,h) == zero[EAbTwHom(ScalarSource,ScalarSource,-2,0)];
assert eabTwHomCompose(h,p) == zero[EAbTwHom(ScalarSource,ScalarMorse,-1,0)];
assert eabTwHomCompose(i,h) == zero[EAbTwHom(ScalarMorse,ScalarSource,-1,0)];

let rx = eabTwEmbed[ScalarMorse,0,0,1](one);
let edge = eabTwComponent[0](eabTwD(rx));
assert edge == eabZTerm[[],0,30]{};
let ix = eabTwHomAct(i,rx);
assert ix == add(eabTwEmbed[ScalarSource,0,0,3](one),add(
    eabTwEmbed[ScalarSource,0,0,4](eabZTerm[[],0,15]{}),
    eabTwEmbed[ScalarSource,0,0,5](neg(five))));
let hc = eabTwHomAct(h,eabTwEmbed[ScalarSource,1,0,2](one));
assert hc == add(eabTwEmbed[ScalarSource,0,0,5](one),eabTwEmbed[ScalarSource,0,0,4](neg(three)));
show ix;
show hc;
let lift = \u : EAbTwH(ScalarMorse,1,0) => eabTwExtAct(eabTwExtClass(i),u);
let descend = \u : EAbTwH(ScalarSource,1,0) => eabTwExtAct(eabTwExtClass(p),u);
let gen = eabTwGen[ScalarMorse,1,0,0];
assert descend(lift(gen)) == gen;

// The length-five path follows the three character lines in cup order 1,2,4.
let b = eabEulerZ[[0,1,2]]{1};
let c = eabEulerZ[[0,1,2]]{2};
let d = eabEulerZ[[0,1,2]]{4};
let u = eabZTerm[[0,1,2],0,1]{0,0,0};
eabTwisted SignedSource[0,1,2]{(0,7),(1,6),(2,4),(2,0),(0,6),(1,4)}{
    (0,4,b),(1,4,u),(1,5,c),(2,3,d),(2,5,u)
};
eabTwMorse SignedMorse(SignedSource){(2,5),(1,4)};
eabTwMorseData[SignedMorse];
let orderedEuler = eabTwComponent[0](eabTwD(eabTwEmbed[SignedMorse,2,0,1](u)));
assert orderedEuler == eabEulerZ[[0,1,2]]{1,2,4};
show orderedEuler;

// Reversing a pivot can force the critical summands into a different order.
eabTwisted Crossing[]{(1,0),(0,0),(1,0),(0,0)}{(0,1,two),(0,3,one),(2,3,three)};
eabTwMorse Ordered(Crossing){(0,3)};
eabTwMorseData[Ordered];
assert eabTwComponent[0](eabTwD(eabTwEmbed[Ordered,0,0,1](one))) == eabZTerm[[],0,-6]{};

// An empty matching leaves the endomorphism identities and has zero homotopy.
eabTwMorse IdentityReduction(ScalarSource){};
assert eabTwHomCompose(eabTwMorseI[IdentityReduction],eabTwMorseP[IdentityReduction])
    == eabTwHomId[IdentityReduction];
assert eabTwMorseH[IdentityReduction] == zero[EAbTwHom(ScalarSource,ScalarSource,-1,0)];

// Matching every summand gives an ordinary zero object.
eabTwisted UnitPair[]{(1,0),(0,0)}{(0,1,neg(one))};
eabTwMorse Vanished(UnitPair){(0,1)};
eabTwMorseData[Vanished];
assert eabTwHomId[Vanished] == zero[EAbTwHom(Vanished,Vanished,0,0)];
assert eabTwMorseH[Vanished] == eabTwHomEntry[UnitPair,UnitPair,-1,0,1,0](neg(one));
eabTwDims[Vanished,0,0];
card (\u : EAbTwH(Vanished,0,0) => S.hi);
card (\u : EAbTwCochain(Vanished,0,0) => S.hi);
