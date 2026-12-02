// Slots b,a,d,c, with D(a)=6b and D(c)=d. Cancel the unit pair (d,c).
let one = eabZTerm[[],0,1]{};
let six = eabZTerm[[],0,6]{};
eabTwisted X[]{(1,0),(0,0),(1,0),(0,0)}{(0,1,six),(2,3,one)};
eabTwMorse R(X){(2,3)};
let dx = zero[EAbTwHom(X,X,1,0)];
let ax = zero[EAbTwHom(X,X,0,0)];
let ar = zero[EAbTwHom(R,R,0,0)];
let A = eabTwDef[X,0]{dx,dx};
let B = eabTwDefTransfer[R](A);
let F = add(eabTwHomEntry[X,X,0,0,2,0](one),eabTwHomEntry[X,X,0,0,3,1](six));
let G = add(eabTwHomEntry[X,X,0,0,1,3](one),eabTwHomEntry[X,X,0,0,0,2](six));
let U = eabTwGauge(A,A,F,ax);
let V = eabTwGauge(A,A,G,ax);
let TU = eabTwGaugeTransfer[R](U);
let TV = eabTwGaugeTransfer[R](V);
assert TU == eabTwGaugeId(B);
assert TV == eabTwGaugeId(B);
let TVU = eabTwGaugeTransfer[R](eabTwGaugeCompose(U,V));
let sixId = add(eabTwHomEntry[R,R,0,0,0,0](six),eabTwHomEntry[R,R,0,0,1,1](six));
assert eabTwGaugeCoeff[2](TVU) == sixId;
let wt = eabTwGaugeTransferComposition[R,2](U,V);
let w = eabTwHomEntry[R,R,-1,0,1,0](one);
assert wt == w;
assert eabTwHomD(wt) == sixId;
assert eabTwGaugeTransferComposition[R,0](U,V) == zero[EAbTwHom(R,R,-1,0)];
assert eabTwGaugeTransferComposition[R,1](U,V) == zero[EAbTwHom(R,R,-1,0)];
eabTwGaugeTransferCompositionWitness[R](U,V);

// Lift an arbitrary reduced gauge whose first-order difference is detected mod 6.
let V1 = eabTwGauge(B,B,eabTwHomId[R],ar);
let I = eabTwGaugeId(B);
assert eabTwGaugeHomotopic(V1,I) == S.lo;
eabTwGaugeHomotopyWitness(V1,I);
let LV = eabTwGaugeLift[R](A,A,V1);
assert eabTwGaugeTransfer[R](LV) == V1;
assert eabTwGaugeCompose(LV,eabTwGaugeInverse(LV)) == eabTwGaugeId(A);
eabTwGaugeTransferLiftWitness[R](A,A,V1);
let V6 = eabTwGauge(B,B,sixId,ar);
assert eabTwGaugeHomotopic(V6,I) == S.hi;
assert eabTwGaugeHomotopyCoeff[1](V6,I) == w;
eabTwGaugeHomotopyWitness(V6,I);

// Change the actual differential of the contractible pair by −t·D on that pair.
let Az = eabTwDef[X,0]{dx};
let Bz = eabTwDef[X,0]{eabTwHomEntry[X,X,1,0,2,3](neg(one))};
let W = eabTwGauge(Az,Bz,eabTwHomEntry[X,X,0,0,3,3](one));
let TW = eabTwGaugeTransfer[R](W);
let LW = eabTwGaugeLift[R](Az,Bz,TW);
assert eabTwGaugeCoeff[1](LW) == eabTwHomEntry[X,X,0,0,2,2](neg(one));
let rw = eabTwGaugeLiftTransfer[R,1](W);
assert rw == eabTwMorseH[R];
assert eabTwHomD(rw) == add(eabTwGaugeCoeff[1](W),neg(eabTwGaugeCoeff[1](LW)));
assert eabTwGaugeHomotopic(W,LW) == S.hi;
eabTwGaugeLiftTransferWitness[R](W);

// A nonzero sign character changes the coefficient systems of odd orders.
eabTwisted Signed[5]{(0,0),(1,0),(0,0)}{(1,2,eabZTerm[[5],0,1]{0})};
eabTwMorse Small(Signed){(1,2)};
let S0 = eabTwDef[Signed,1]{zero[EAbTwHom(Signed,Signed,1,1)]};
let S1 = eabTwDef[Signed,1]{eabTwHomEntry[Signed,Signed,1,1,0,0](eabZTerm[[5],1,2]{1})};
let SU = eabTwGauge(S0,S1,eabTwHomEntry[Signed,Signed,0,1,0,0](eabZTerm[[5],1,-1]{0}));
let ST = eabTwGaugeTransfer[Small](SU);
assert eabTwGaugeCoeff[1](ST) == eabTwHomEntry[Small,Small,0,1,0,0](eabZTerm[[5],1,-1]{0});
assert eabTwGaugeLift[Small](S0,S1,ST) == SU;
assert eabTwGaugeLiftTransfer[Small,1](SU) == zero[EAbTwHom(Signed,Signed,-1,1)];
let empty = eabTwDef[Signed,1]{};
let transport = \g : EAbTwGauge(Signed,1,0) => eabTwGaugeTransfer[Small](g);
let EI = eabTwGaugeId(empty);
let ET = transport(EI);
assert ET == eabTwGaugeId(eabTwDef[Small,1]{});
assert eabTwGaugeLift[Small](empty,empty,ET) == EI;
assert eabTwGaugeHomotopyCoeff[0](EI,EI) == zero[EAbTwHom(Signed,Signed,-1,0)];
