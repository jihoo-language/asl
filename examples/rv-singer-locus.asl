let h0 = singerGen[1,0,0];
let h1 = singerGen[1,1,0];
let h2 = singerGen[1,3,0];

// The middle triple has a nonzero class and no effective last-filler correction.
let triple = singerHigherClass(h0,h1,h0);
singerHigherLocus(h0,h1,h0);
assert singerHigherContains(triple,h0,h1,h0) == S.hi;
assert singerHigherContains(zero[Ext(2,4)],h0,h1,h0) == S.lo;
singerHigherChoice(zero[Ext(2,4)],h0,h1,h0);

// For the quartet, varying F3 on (h0, h1, h2*h0) removes the obstruction.
let fourth = singerHigherClass(h0,h1,h2,h0);
assert fourth == yoneda(singerImage(h2),singerImage(h2));
singerHigherLocus(h0,h1,h2,h0);
assert singerHigherContains(fourth,h0,h1,h2,h0) == S.hi;
assert singerHigherContains(zero[Ext(2,8)],h0,h1,h2,h0) == S.hi;
singerHigherChoice(zero[Ext(2,8)],h0,h1,h2,h0);

// A single parameter for (h0,h0,h0,h0) occurs twice. Its outer actions cancel.
// The correction below uses the surviving slot with the last two factors multiplied.
let h0h2 = yoneda(singerImage(h0),singerImage(h2));
singerHigherLocus(h0,h0,h0,h0,h0);
assert singerHigherContains(h0h2,h0,h0,h0,h0,h0) == S.hi;
singerHigherChoice(h0h2,h0,h0,h0,h0,h0);

// Membership also evaluates its Singer operands inside functions.
let vanishes = \z : Singer(1,0) => singerHigherContains(zero[Ext(2,4)],h0,h1,z);
assert vanishes(h0) == S.lo;
assert vanishes(add(h0,h0)) == S.hi;
