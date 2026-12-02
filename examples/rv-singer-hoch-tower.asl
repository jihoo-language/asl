// The d2 source restricts to rank two, with a nonzero boundary in rank three.
let x = singerHochPageGen[4,8,0,2,1,1,1];
let a = singerHochPageLift(x);
let partial = singerHochTowerPartial(x);
let shell = singerHochTowerBoundary(x);
let c = singerHochRestrict[3,8](singerHochD(a));
assert partial == singerHHClass(singerHochRestrict[2,8](a));
assert shell == singerRelHHClass[2,8](c);
assert shell == singerHHConnect[3,8](partial);
assert shell == singerRelHHGen[2,8,3,8,0,2,0];
assert singerHochPageClass[2,3](singerHochD(a)) == singerHochPageD(x);
let boundaryAt = \z : SingerHochPage(4,8,0,2,1,1) => singerHochTowerBoundary(z);
assert boundaryAt(x) == shell;
assert boundaryAt(add(x,x)) == zero[SingerRelHH(2,8,3,8,0,2)];
let xOther = singerHochPageGen[4,8,0,2,1,1,2];
assert boundaryAt(add(x,xOther)) == zero[SingerRelHH(2,8,3,8,0,2)];
assert singerHochTowerPartial(add(x,xOther)) == add(partial,singerHochTowerPartial(xOther));
singerHochTowerData(x);

// This representative change produces a shell witness with nonzero differential.
let y = singerHochPageGen[4,6,1,1,2,3,0];
let yLift = singerHochPageLift(y);
let yLow = singerHochRestrict[3,6](yLift);
let yRep = singerHHRep(singerHochTowerPartial(y));
let yPrimitive = singerHochPrimitive(add(yLow,yRep));
assert yPrimitive == singerHochGen[3,6,1,1,2];
let yCanonical = singerHochZeroExtend[4,6](yRep);
let yCorrection = singerHochD(singerHochZeroExtend[4,6](yPrimitive));
let yWitness = singerHochTowerWitness(y);
assert yWitness == add(add(yLift,yCanonical),yCorrection);
assert singerHochRestrict[3,6](yWitness) == zero[SingerHoch(3,6,1,2)];
assert singerHochD(yWitness) == add(singerHochD(yLift),singerHochD(yCanonical));
assert singerHochD(yWitness) == add(
  add(singerHochGen[4,6,1,3,2],singerHochGen[4,6,1,3,24]),
  add(singerHochGen[4,6,1,3,29],singerHochGen[4,6,1,3,35])
);
singerHochTowerData(y);
show yWitness;

// This lift is closed. Its shell witness is a nonzero closed cochain.
let z = singerHochPageGen[4,11,0,1,2,3,0];
let zWitness = singerHochTowerWitness(z);
assert singerHochD(singerHochPageLift(z)) == zero[SingerHoch(4,11,0,3)];
assert singerHochTowerBoundary(z) == zero[SingerRelHH(3,11,4,11,0,3)];
assert singerHochPageD(z) == zero[SingerHochPage(4,11,0,1,3,4)];
assert zWitness == add(singerHochGen[4,11,0,2,16],singerHochGen[4,11,0,2,48]);
assert singerHochD(zWitness) == zero[SingerHoch(4,11,0,3)];
singerHochTowerData(z);
show zWitness;

let unit = singerHochPageGen[2,0,0,1,0,0,0];
assert singerHochTowerPartial(unit) == singerHHGen[0,0,0,0,0];
assert singerHochTowerWitness(unit) == zero[SingerHoch(1,0,0,0)];
