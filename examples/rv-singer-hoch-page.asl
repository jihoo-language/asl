// Page zero retains the rank-preserving part of the Hochschild differential.
singerHochPageDims[4,8,0,0,1,2];
singerHochPageDims[4,8,0,1,1,1];
singerHochPageDims[4,8,0,2,1,1];
singerHochPageDims[4,11,0,2,1,1];

let x = singerHochPageGen[4,8,0,2,1,1,1];
let dx = singerHochPageD(x);
let lift = singerHochPageLift(x);
assert singerHochPageClass[2,1](lift) == x;
assert singerHochPageClass[2,3](singerHochD(lift)) == dx;
assert dx == singerHochPageGen[4,8,0,2,2,3,0];
assert singerHochPageD(dx) == zero[SingerHochPage(4,8,0,2,3,5)];
assert add(x,x) == zero[SingerHochPage(4,8,0,2,1,1)];
let applyD = \a : SingerHochPage(4,8,0,2,1,1) => singerHochPageD(a);
assert applyD(x) == dx;
assert applyD(add(x,x)) == zero[SingerHochPage(4,8,0,2,2,3)];
show lift;
show dx;
