// Slot order is b, c, e, a. The only base differential is D(e)=6b.
eabTwisted K[]{(2,0),(1,0),(1,0),(0,0)}{(0,2,eabZTerm[[],0,6]{})};
let one = eabZTerm[[],0,1]{};
let six = eabZTerm[[],0,6]{};
let ac = eabTwHomEntry[K,K,1,0,1,3](one);
let cb = eabTwHomEntry[K,K,1,0,0,1](six);
let eb = eabTwHomEntry[K,K,1,0,0,2](one);
let ae = eabTwHomEntry[K,K,1,0,2,3](one);
let a1 = add(add(ac,cb),eb);
let a2 = add(neg(ae),eabTwHomEntry[K,K,1,0,0,1](eabZTerm[[],0,3]{}));
let empty = eabTwDef[K,0]{};
let canonical = \x : EAbTwDef(K,0,0) => eabTwDefObstruction(x);
assert canonical(empty) == zero[EAbTwHom(K,K,2,0)];
let jet1 = eabTwDefExtend(empty,a1);
assert eabTwDefObstruction(jet1) == eabTwHomCompose(a1,a1);
assert eabTwHomD(eabTwDefPrimitive(jet1)) == eabTwDefObstruction(jet1);
let blocked = eabTwDef[K,0]{a1,a2};
let obs2 = eabTwDefObstruction(blocked);
assert eabTwHomGet[0,3](eabTwHomCompose(a1,a2)) == eabZTerm[[],0,3]{};
assert eabTwHomGet[0,3](eabTwHomCompose(a2,a1)) == eabZTerm[[],0,-1]{};
assert obs2 == add(eabTwHomCompose(a1,a2),eabTwHomCompose(a2,a1));
assert eabTwHomGet[0,3](obs2) == eabZTerm[[],0,2]{};
assert eabTwDefClass(blocked) == eabTwExtClass(obs2);
eabTwDefNext(blocked);
eabTwDefModel Blocked(blocked);
eabTwDims[Blocked,0,0];
eabTwDims[Blocked,1,0];
eabTwDims[Blocked,2,0];

// Changing 3b to 7b makes the new curvature equal to D(ae).
let a2Good = add(neg(ae),eabTwHomEntry[K,K,1,0,0,1](eabZTerm[[],0,7]{}));
let good = eabTwDef[K,0]{a1,a2Good};
let automatic = eabTwDefLift(good);
assert eabTwDefPrimitive(good) == ae;
assert eabTwDefCoeff[3](automatic) == neg(ae);
assert automatic == eabTwDefExtend(good,neg(ae));
assert eabTwDefTruncate[2](automatic) == good;
assert eabTwHomD(eabTwDefCoeff[3](automatic)) == neg(eabTwDefObstruction(good));
eabTwDefNext(good);
eabTwDefModel Good(good);
eabTwDims[Good,0,0];
eabTwDims[Good,1,0];
eabTwDims[Good,2,0];

// The top gauge identity is checked on actual degree-zero and degree-one matrices.
let trialW = add(eabTwHomEntry[K,K,0,0,2,1](eabZTerm[[],0,2]{}),eabTwHomEntry[K,K,0,0,0,0](neg(one)));
let alternateTerm = add(eabTwDefCoeff[3](automatic),neg(eabTwHomD(trialW)));
let alternate = eabTwDefExtend(good,alternateTerm);
assert eabTwHomGet[0,1](eabTwDefCoeff[3](alternate)) == eabZTerm[[],0,-12]{};
assert eabTwDefDifference(automatic,alternate) == zero[EAbTwExt(K,K,1,0)];
let w = eabTwDefGauge(automatic,alternate);
assert eabTwHomD(w) == eabTwHomD(trialW);
eabTwDefModel Auto(automatic);
eabTwDefModel Alternate(alternate);
eabTwDims[Auto,2,0];
eabTwDims[Alternate,2,0];

// An order-six jet whose first obstruction after the quadratic equation is next.
let quietA1 = add(ac,cb);
let quietA2 = neg(ae);
let z = zero[EAbTwHom(K,K,1,0)];
let high = eabTwDef[K,0]{quietA1,quietA2,z,z,z,eabTwHomEntry[K,K,1,0,0,1](eabZTerm[[],0,2]{})};
assert eabTwDefObstruction(eabTwDefTruncate[5](high)) == zero[EAbTwHom(K,K,2,0)];
assert eabTwDefObstruction(high) == obs2;
eabTwDefNext(high);

// The odd coefficient is twisted; its square is untwisted and nonzero.
eabTwisted Line[5]{(0,1)}{};
let x = eabEulerZ[[5]]{1};
let odd = eabTwHomEntry[Line,Line,1,1,0,0](x);
let twistedJet = eabTwDef[Line,1]{odd};
let makeJet = \p : EAbTwExt(Line,Line,1,1) => eabTwDef[Line,1]{eabTwExtRep(p)};
let oddClass = eabTwExtClass(odd);
assert eabTwDefCoeff[1](makeJet(oddClass)) == eabTwExtRep(oddClass);
assert eabTwDefCoeff[1](makeJet(zero[EAbTwExt(Line,Line,1,1)])) == zero[EAbTwHom(Line,Line,1,1)];
assert eabTwDefDifference(twistedJet,makeJet(zero[EAbTwExt(Line,Line,1,1)])) == oddClass;
assert eabTwDefCoeff[1](twistedJet) == odd;
assert eabTwHomGet[0,0](eabTwDefObstruction(twistedJet)) == eabEulerZ[[5]]{1,1};
eabTwDefNext(twistedJet);
eabTwDefModel TwistedLine(twistedJet);
show twistedJet;
