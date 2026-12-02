// A rank-two shell corrects the nonclosed zero extension.
singerHHWindowData[1,3,2,3,0,1];
let unary = singerHHGen[1,3,0,1,0];
let uncorrected = singerHochZeroExtend[2,3](singerHHRep(unary));
assert uncorrected == singerHochGen[2,3,0,1,0];
let shellCorrection = singerHochGen[2,3,0,1,5];
let differential = add(singerHochGen[2,3,0,2,1],singerHochGen[2,3,0,2,3]);
assert singerHochD(uncorrected) == differential;
assert singerHochD(shellCorrection) == differential;
let extendUnary = \x : SingerHH(1,3,0,1) => singerHHExtendCochain[2,3](x);
let corrected = extendUnary(unary);
assert corrected == add(uncorrected,shellCorrection);
assert singerHochD(corrected) == zero[SingerHoch(2,3,0,2)];
assert singerHochRestrict[1,3](corrected) == singerHHRep(unary);
assert singerHHRestrict[1,3](singerHHExtend[2,3](unary)) == unary;
show corrected;

// The arity-two class in (3,6) has a nonzero connecting class in the shell.
singerHHWindowData[3,6,4,6,1,2];
let blocked = singerHHGen[3,6,1,2,0];
let obstruction = singerHHConnect[4,6](blocked);
assert obstruction == add(singerRelHHGen[3,6,4,6,1,3,1],singerRelHHGen[3,6,4,6,1,3,2]);
let rawDifferential = singerHochD(singerHochZeroExtend[4,6](singerHHRep(blocked)));
assert singerRelHHClass[3,6](rawDifferential) == obstruction;
let shell = singerRelHHRep(obstruction);
assert singerHochD(shell) == zero[SingerHoch(4,6,1,4)];
assert singerHochRestrict[3,6](shell) == zero[SingerHoch(3,6,1,3)];
assert singerRelHHClass[3,6](shell) == obstruction;
assert add(obstruction,obstruction) == zero[SingerRelHH(3,6,4,6,1,3)];
show obstruction;

// T is natural under restriction, and its small-window class admits a lift.
singerHHWindowData[3,6,4,6,1,3];
let smallT = singerHochTertiary[3,6];
let largeT = singerHochTertiary[4,6];
assert singerHochRestrict[3,6](largeT) == smallT;
let smallClass = singerHHClass(smallT);
assert singerHHRestrict[3,6](singerHHClass(largeT)) == smallClass;
let connecting = \x : SingerHH(3,6,1,3) => singerHHConnect[4,6](x);
assert connecting(smallClass) == zero[SingerRelHH(3,6,4,6,1,4)];
let lift = singerHHExtendCochain[4,6](smallClass);
assert singerHochRestrict[3,6](lift) == singerHHRep(smallClass);

// Extending to rank two succeeds for every unary class, but rank three obstructs one direction.
singerHHWindowData[1,6,2,6,0,1];
singerHHWindowData[1,6,3,6,0,1];

// A strict stem bound also removes coordinates.
singerHHWindowData[2,0,2,3,0,1];
let mixedStem = add(singerHochGen[2,3,0,1,1],singerHochGen[2,3,0,1,3]);
assert singerHochRestrict[2,0](mixedStem) == singerHochGen[2,0,0,1,1];
assert singerHochD(singerHochRestrict[2,0](mixedStem)) == singerHochRestrict[2,0](singerHochD(mixedStem));

// Equal windows have identity restriction. At arity zero, the unit extends.
singerHHWindowData[2,0,2,0,0,1];
let same = singerHHGen[2,0,0,1,0];
assert singerHHRestrict[2,0](same) == same;
assert singerHHConnect[2,0](same) == zero[SingerRelHH(2,0,2,0,0,2)];
assert singerHHExtend[2,0](same) == same;
singerHHWindowData[0,0,2,0,0,0];
let unit = singerHHGen[0,0,0,0,0];
assert singerHHExtendCochain[2,0](unit) == singerHochGen[2,0,0,0,0];
