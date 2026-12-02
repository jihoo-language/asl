// The four slots are b,a,d,c, with d(a)=6b and d(c)=d.
let a1 = eabZTerm[[],0,1]{};
let a6 = eabZTerm[[],0,6]{};
eabTwisted X[]{(1,0),(0,0),(1,0),(0,0)}{(0,1,a6),(2,3,a1)};
eabTwMorse R(X){(2,3)};
let f = add(eabTwHomEntry[X,X,0,0,3,1](a6),eabTwHomEntry[X,X,0,0,2,0](a1));
let g = add(eabTwHomEntry[X,X,0,0,1,3](a1),eabTwHomEntry[X,X,0,0,0,2](a6));
let s = eabTwHomEntry[X,X,1,0,2,3](a1);
assert eabTwMorseTransfer[R,R](f) == zero[EAbTwHom(R,R,0,0)];
assert eabTwMorseTransfer[R,R](g) == zero[EAbTwHom(R,R,0,0)];
let t = eabTwHomEntry[R,R,-1,0,1,0](a1);
let db = eabTwHomEntry[R,R,0,0,0,0](a6);
let da = eabTwHomEntry[R,R,0,0,1,1](a6);
let d = add(db,da);
assert eabTwMorseTransfer[R,R,R](f,g) == t;
assert eabTwMorseTransfer[R,R,R,R](f,s,g) == t;
assert eabTwMorseTransfer[R,R,R,R,R,R,R,R,R](f,s,s,s,s,s,s,g) == t;
assert eabTwMorseTransfer[R,R,R](eabTwHomCompose(f,s),g) == da;
assert eabTwMorseTransfer[R,R,R](f,eabTwHomCompose(s,g)) == db;
assert eabTwMorseCoherence[R,R,R,R](f,s,g) == d;
assert eabTwMorseCoherence[R,R,R,R,R,R,R,R,R](f,s,s,s,s,s,s,g) == d;
assert eabTwHomD(t) == d;
show t;
show d;

let id = eabTwHomId[X];
assert eabTwMorseTransfer[R,R](id) == eabTwHomId[R];
eabTwMorse Q(X){};
assert eabTwMorseTransfer[R,Q](id) == eabTwHomCompose(eabTwMorseI[R],eabTwMorseP[Q]);
let closedUp = eabTwHomEntry[X,X,1,0,0,3](a1);
assert eabTwMorseTransfer[R,R,R](f,closedUp) == eabTwHomEntry[R,R,0,0,0,0](a1);
assert eabTwMorseTransfer[R,R,R,R](id,f,closedUp) == zero[EAbTwHom(R,R,-1,0)];
assert eabTwMorseTransfer[R,R,R,R](f,id,closedUp) == zero[EAbTwHom(R,R,-1,0)];
assert eabTwMorseTransfer[R,R,R,R](f,closedUp,id) == zero[EAbTwHom(R,R,-1,0)];
assert eabTwMorseCoherence[R,R,R,R](f,id,closedUp) == zero[EAbTwHom(R,R,0,0)];

// Raising the middle object's shifts changes the degrees to +1 and -1.
// The two input-derivative terms have a 12 on opposite diagonal entries.
// The negative cut gives -6 times the identity.
let a12 = eabZTerm[[],0,12]{};
eabTwisted Y[]{(2,0),(1,0),(2,0),(1,0)}{(0,1,a6),(2,3,a1)};
eabTwMorse S(Y){(2,3)};
let fUp = add(eabTwHomEntry[X,Y,1,0,3,1](a6),eabTwHomEntry[X,Y,1,0,2,0](a1));
let gDown = add(eabTwHomEntry[Y,X,-1,0,1,3](a1),eabTwHomEntry[Y,X,-1,0,0,2](a6));
assert eabTwHomD(fUp) == eabTwHomEntry[X,Y,2,0,2,1](a12);
assert eabTwHomD(gDown) == eabTwHomEntry[Y,X,0,0,0,3](a12);
assert eabTwMorseTransfer[R,S,R](fUp,gDown) == t;
assert eabTwMorseTransfer[R,S,R](eabTwHomD(fUp),gDown) == add(da,da);
assert eabTwMorseTransfer[R,S,R](fUp,eabTwHomD(gDown)) == add(db,db);
assert eabTwMorseCoherence[R,S,R](fUp,gDown) == d;
show eabTwMorseCoherence[R,S,R](fUp,gDown);

// A nontrivial coefficient system adds the signed base differential.
let x1 = eabZTerm[[0],0,1]{0};
let x6 = eabZTerm[[0],0,6]{0};
let sign1 = eabZTerm[[0],1,1]{0};
let sign6 = eabZTerm[[0],1,6]{0};
eabTwisted Local[0]{(1,0),(0,0),(1,0),(0,0)}{(0,1,x6),(2,3,x1)};
eabTwMorse L(Local){(2,3)};
let tf = add(eabTwHomEntry[Local,Local,0,1,3,1](sign6),eabTwHomEntry[Local,Local,0,1,2,0](sign1));
let tg = add(eabTwHomEntry[Local,Local,0,0,1,3](x1),eabTwHomEntry[Local,Local,0,0,0,2](x6));
let localT = eabTwMorseTransfer[L,L,L](tf,tg);
assert localT == eabTwHomEntry[L,L,-1,1,1,0](sign1);
let localD = eabTwMorseCoherence[L,L,L](tf,tg);
assert localD == eabTwHomD(localT);
assert eabTwHomGet[1,0](localD) == eabZTerm[[0],1,2]{1};
show localD;
