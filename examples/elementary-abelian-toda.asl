// U is concentrated in degree one and C6 is the cone on multiplication by six.
eabTwisted U[]{(1,0)}{};
eabTwisted C6[]{(1,0),(0,0)}{(0,1,eabZTerm[[],0,6]{})};
let f = eabTwExtClass(eabTwHomEntry[U,U,0,0,0,0](eabZTerm[[],0,6]{}));
let g = eabTwExtClass(eabTwHomEntry[U,C6,0,0,0,0](eabZTerm[[],0,1]{}));
let h = eabTwExtClass(eabTwHomEntry[C6,U,1,0,0,1](eabZTerm[[],0,1]{}));
let id = eabTwExtClass(eabTwHomId[U]);
let seven = eabTwExtClass(eabTwHomEntry[U,U,0,0,0,0](eabZTerm[[],0,7]{}));
let zeroU = zero[EAbTwExt(U,U,0,0)];
let base = eabTwTodaBase(f,g,h);
assert eabTwTodaContains(f,g,h,base) == S.hi;
assert eabTwTodaContains(f,g,h,id) == S.hi;
assert eabTwTodaContains(f,g,h,seven) == S.hi;
assert eabTwTodaContains(f,g,h,zeroU) == S.lo;
eabTwTodaData(f,g,h);
eabTwTodaWitness(f,g,h,zeroU);
eabTwTodaWitness(f,g,h,seven);

let u = eabTwTodaU(f,g,h,seven);
let v = eabTwTodaV(f,g,h,seven);
let w = eabTwTodaNull(f,g,h,seven);
let fRep = eabTwExtRep(f);
let gRep = eabTwExtRep(g);
let hRep = eabTwExtRep(h);
assert eabTwHomD(u) == eabTwHomCompose(fRep,gRep);
assert eabTwHomD(v) == eabTwHomCompose(gRep,hRep);
let z = add(eabTwHomCompose(u,hRep),eabTwHomCompose(fRep,v));
assert eabTwHomD(w) == add(z,neg(eabTwExtRep(seven)));
assert eabTwHomGet[1,0](u) == eabZTerm[[],0,1]{};
let gHomotopic = eabTwExtClass(add(gRep,eabTwHomD(u)));
assert gHomotopic == g;
assert eabTwTodaBase(f,gHomotopic,h) == base;

// The target is now Z/12, with an order-six quotient and a nonzero final primitive.
eabTwisted C18[]{(1,0),(0,0)}{(0,1,eabZTerm[[],0,18]{})};
eabTwisted C12[]{(1,0),(0,0)}{(0,1,eabZTerm[[],0,12]{})};
let ff = eabTwExtClass(eabTwHomEntry[U,U,0,0,0,0](eabZTerm[[],0,18]{}));
let gg = eabTwExtClass(eabTwHomEntry[U,C18,0,0,0,0](eabZTerm[[],0,1]{}));
let hh = eabTwExtClass(eabTwHomEntry[C18,C12,1,0,0,1](eabZTerm[[],0,1]{}));
let sevenTorsion = eabTwExtClass(eabTwHomEntry[U,C12,0,0,0,0](eabZTerm[[],0,7]{}));
let torsionMember = \a : EAbTwExt(U,C12,0,0) => eabTwTodaContains(ff,gg,hh,a);
assert torsionMember(sevenTorsion) == S.hi;
assert torsionMember(zero[EAbTwExt(U,C12,0,0)]) == S.lo;
let torsionNull = eabTwTodaNull(ff,gg,hh,sevenTorsion);
assert eabTwHomGet[1,0](torsionNull) == eabZTerm[[],0,1]{};
assert eabTwHomGet[0,0](eabTwHomD(torsionNull)) == eabZTerm[[],0,12]{};
eabTwTodaData(ff,gg,hh);
eabTwTodaWitness(ff,gg,hh,sevenTorsion);

// All three zero inputs give the singleton bracket in a free target.
eabTwTodaWitness(zeroU,zeroU,zero[EAbTwExt(U,U,1,0)],id);

// A degree-two input with nonzero character gives a singleton twisted bracket.
eabTwisted LineU[5]{(1,0)}{};
eabTwisted LineC[5]{(1,0),(0,0)}{(0,1,eabZTerm[[5],0,6]{0})};
let lineF = eabTwExtClass(eabTwHomEntry[LineU,LineU,0,0,0,0](eabZTerm[[5],0,6]{0}));
let lineG = eabTwExtClass(eabTwHomEntry[LineU,LineC,0,0,0,0](eabZTerm[[5],0,1]{0}));
let line = eabEulerZ[[5]]{1};
let lineH = eabTwExtClass(eabTwHomEntry[LineC,LineU,2,1,0,1](line));
let lineY = eabTwExtClass(eabTwHomEntry[LineU,LineU,1,1,0,0](line));
assert eabTwTodaBase(lineF,lineG,lineH) == lineY;
assert eabTwTodaContains(lineF,lineG,lineH,zero[EAbTwExt(LineU,LineU,1,1)]) == S.lo;
let lineU = eabTwTodaU(lineF,lineG,lineH,lineY);
let lineV = eabTwTodaV(lineF,lineG,lineH,lineY);
let lineW = eabTwTodaNull(lineF,lineG,lineH,lineY);
let lineZ = add(eabTwHomCompose(lineU,eabTwExtRep(lineH)),neg(eabTwHomCompose(eabTwExtRep(lineF),lineV)));
assert eabTwHomD(lineW) == add(lineZ,neg(eabTwExtRep(lineY)));
eabTwTodaData(lineF,lineG,lineH);
