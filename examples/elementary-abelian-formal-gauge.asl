let one = eabZTerm[[],0,1]{};
let two = eabZTerm[[],0,2]{};
let six = eabZTerm[[],0,6]{};
eabTwisted K[]{(1,0),(0,0)}{};
let t6 = eabTwHomEntry[K,K,1,0,0,1](six);
let t2 = eabTwHomEntry[K,K,1,0,0,1](two);
let A = eabTwDef[K,0]{t6,zero[EAbTwHom(K,K,1,0)]};
let B = eabTwDef[K,0]{t6,t6};
let C = eabTwDef[K,0]{t6,t2};
let w = eabTwHomEntry[K,K,0,0,0,0](one);
let explicit = eabTwGauge(A,B,w,zero[EAbTwHom(K,K,0,0)]);
let u = eabTwGaugeSolve(A,B);
assert eabTwGaugeExists(A,B) == S.hi;
assert eabTwGaugeExists(A,C) == S.lo;
assert eabTwGaugeSource(u) == A;
assert eabTwGaugeTarget(u) == B;
assert eabTwGaugeCoeff[0](u) == eabTwHomId[K];
assert eabTwGaugeSource(explicit) == A;
assert eabTwGaugeTarget(explicit) == B;
let ui = eabTwGaugeInverse(u);
assert eabTwGaugeCompose(u,ui) == eabTwGaugeId(A);
assert eabTwGaugeCompose(ui,u) == eabTwGaugeId(B);
assert eabTwGaugeCompose(u,eabTwGaugeId(eabTwDef[K,0]{t6,t6})) == u;
assert eabTwGaugeSolve(B,B) == eabTwGaugeId(B);
eabTwGaugeWitness(A,B);
eabTwGaugeWitness(A,C);
show u;

// The coefficient matrices of two automorphisms generate a nonzero commutator.
eabTwisted T[]{(0,0),(0,0)}{};
let t0 = zero[EAbTwHom(T,T,1,0)];
let A0 = eabTwDef[T,0]{t0,t0};
let w0 = zero[EAbTwHom(T,T,0,0)];
let e12 = eabTwHomEntry[T,T,0,0,0,1](one);
let e21 = eabTwHomEntry[T,T,0,0,1,0](one);
let U = eabTwGauge(A0,A0,e12,w0);
let V = eabTwGauge(A0,A0,e21,w0);
let first = eabTwGaugeCompose(eabTwGaugeInverse(V),eabTwGaugeInverse(U));
let comm = eabTwGaugeCompose(eabTwGaugeCompose(first,V),U);
let d = add(eabTwHomEntry[T,T,0,0,0,0](one),neg(eabTwHomEntry[T,T,0,0,1,1](one)));
assert eabTwGaugeCoeff[1](comm) == w0;
assert eabTwGaugeCoeff[2](comm) == d;
show eabTwGaugeCoeff[2](comm);

// A sign character changes the first coefficient's own coefficient system.
eabTwisted L[0]{(0,0)}{};
let signedTwo = eabTwHomEntry[L,L,1,1,0,0](eabZTerm[[0],1,2]{1});
let D = eabTwDef[L,1]{zero[EAbTwHom(L,L,1,1)]};
let E = eabTwDef[L,1]{signedTwo};
let v = eabTwGaugeSolve(D,E);
assert eabTwGaugeCoeff[1](v) == eabTwHomEntry[L,L,0,1,0,0](eabZTerm[[0],1,-1]{0});
assert eabTwGaugeCompose(v,eabTwGaugeInverse(v)) == eabTwGaugeId(D);
show v;

let empty = eabTwDef[K,0]{};
let trivial = eabTwGauge(empty,empty);
let src = \g : EAbTwGauge(K,0,0) => eabTwGaugeSource(g);
assert src(trivial) == empty;
assert eabTwGaugeInverse(trivial) == eabTwGaugeId(empty);
