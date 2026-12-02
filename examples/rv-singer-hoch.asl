// The rank-two, stem-zero window has a nonzero boundary in arity two.
singerHochDims[2,0,0,0];
singerHochDims[2,0,0,1];
singerHochDims[2,0,0,2];
let differential = \x : SingerHoch(2,0,0,1) => singerHochD(x);
let boundary = singerHochGen[2,0,0,2,0];
let antecedent = singerHochPrimitive(boundary);
assert antecedent == singerHochGen[2,0,0,1,1];
assert differential(antecedent) == boundary;
assert singerHHClass(boundary) == zero[SingerHH(2,0,0,2)];
let cocycle = singerHochGen[2,0,0,1,0];
let class = singerHHGen[2,0,0,1,0];
assert differential(cocycle) == zero[SingerHoch(2,0,0,2)];
assert singerHHClass(cocycle) == class;
assert singerHHRep(class) == cocycle;
assert add(class,class) == zero[SingerHH(2,0,0,1)];

// The tertiary cochain vanishes in the smaller window.
singerHochDims[3,0,1,3];
assert singerHochTertiary[3,0] == zero[SingerHoch(3,0,1,3)];
singerHochDims[3,1,1,3];
let tertiary = singerHochTertiary[3,1];
assert tertiary == singerHochGen[3,1,1,3,1];
let tertiaryClass = singerHHClass(tertiary);
assert tertiaryClass == singerHHGen[3,1,1,3,0];
show tertiaryClass;

// Arity four is present in this larger window, so the cycle check uses its differential.
singerHochDims[4,6,1,3];
let wideTertiary = singerHochTertiary[4,6];
assert singerHochD(wideTertiary) == zero[SingerHoch(4,6,1,4)];
assert singerHHClass(wideTertiary) == add(singerHHGen[4,6,1,3,1],
    add(singerHHGen[4,6,1,3,2],singerHHGen[4,6,1,3,3]));
