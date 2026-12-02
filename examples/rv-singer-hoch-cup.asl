let a = singerHHGen[3,5,0,1,0];
let b = singerHHGen[3,5,0,1,1];
let multiply = \x : SingerHH(3,5,0,1) => singerHHCup(x,b);
assert multiply(a) == singerHHGen[3,5,0,2,0];
assert multiply(a) == singerHHClass(singerHochCup(singerHHRep(a),singerHHRep(b)));
assert multiply(zero[SingerHH(3,5,0,1)]) == zero[SingerHH(3,5,0,2)];
show multiply(a);

let tertiary = singerHHClass(singerHochTertiary[4,2]);
let fourth = singerHHCup(singerHHGen[4,2,0,1,0],tertiary);
assert fourth == singerHHGen[4,2,1,4,0];
show fourth;

let f = singerHochGen[3,0,0,1,1];
let g = singerHochGen[3,0,0,1,0];
let fg = singerHochCup(f,g);
assert fg == singerHochGen[3,0,0,2,2];
assert singerHochD(fg) == singerHochGen[3,0,0,3,0];
assert singerHochD(fg) == add(singerHochCup(singerHochD(f),g),singerHochCup(f,singerHochD(g)));
assert singerHochCup(singerHochCup(g,g),g) == singerHochCup(g,singerHochCup(g,g));

let p = singerHochPageClass[0,2](f);
let q = singerHochPageClass[0,1](g);
let pq = singerHochPageCup(p,q);
assert pq == singerHochPageClass[0,3](fg);
let dpq = singerHochPageD(pq);
assert dpq == singerHochPageGen[3,0,0,0,3,3,0];
assert dpq == add(singerHochPageCup(singerHochPageD(p),q),singerHochPageCup(p,singerHochPageD(q)));
show dpq;

let x = singerHochPageClass[2,1](add(singerHochGen[3,5,0,1,0],singerHochGen[3,5,0,1,2]));
let y = singerHochPageClass[2,1](add(singerHochGen[3,5,0,1,0],singerHochGen[3,5,0,1,5]));
let xy = singerHochPageCup(x,y);
assert xy == singerHochPageClass[2,2](add(
    singerHochGen[3,5,0,2,0], add(singerHochGen[3,5,0,2,3],singerHochGen[3,5,0,2,6])
));
show xy;
