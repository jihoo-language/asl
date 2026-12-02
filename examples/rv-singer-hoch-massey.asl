// Closed representatives in the R=4, N=8 window.
let a = add(
    add(singerHochGen[4,8,0,1,0],singerHochGen[4,8,0,1,3]),
    add(add(singerHochGen[4,8,0,1,6],singerHochGen[4,8,0,1,9]),
        add(singerHochGen[4,8,0,1,10],singerHochGen[4,8,0,1,12]))
);
let c = add(singerHochGen[4,8,1,3,30],singerHochGen[4,8,1,3,45]);
let x = singerHHClass(a);
let z = singerHHClass(c);
let correction = singerHHClass(add(
    add(singerHochGen[4,8,1,3,6],singerHochGen[4,8,1,3,9]),
    add(singerHochGen[4,8,1,3,21],
        add(singerHochGen[4,8,1,3,23],singerHochGen[4,8,1,3,82]))
));

let aRep = singerHHRep(x);
let cRep = singerHHRep(z);
let ab = singerHochCup(aRep,aRep);
let bc = singerHochCup(aRep,cRep);
let u = singerHochPrimitive(ab);
let v = singerHochPrimitive(bc);
assert singerHochD(u) == ab;
assert singerHochD(v) == bc;
let omega = singerHHMasseyCochain(x,x,z);
let origin = singerHHMassey(x,x,z);
assert omega == add(singerHochCup(aRep,v),singerHochCup(u,cRep));
assert singerHHClass(omega) == origin;
assert singerHochD(omega) == zero[SingerHoch(4,8,1,5)];

let delta = singerHHCup(x,correction);
let alternate = add(origin,delta);
let none = zero[SingerHH(4,8,1,4)];
assert singerHHMasseyContains(origin,x,x,z) == S.hi;
assert singerHHMasseyContains(alternate,x,x,z) == S.hi;
assert singerHHMasseyContains(none,x,x,z) == S.lo;
assert singerHHClass(singerHHMasseyLift(alternate,x,x,z)) == alternate;
let zeroMiddle = zero[SingerHH(4,8,0,1)];
assert singerHHMassey(x,zeroMiddle,z) == none;
assert singerHHMasseyContains(delta,x,zeroMiddle,z) == S.hi;
show origin;
show alternate;
singerHHMasseyChoice(alternate,x,x,z);
singerHHMasseyChoice(none,x,x,z);
