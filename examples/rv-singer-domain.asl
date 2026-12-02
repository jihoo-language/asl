let unit = singerGen[0,0,0];
let h0 = singerGen[1,0,0];
let h1 = singerGen[1,1,0];
let h2 = singerGen[1,3,0];

assert singerProduct(unit, h0) == h0;
assert singerProduct(h0, h1) == zero[Singer(2,1)];
let h0h2 = singerProduct(h0, h2);
assert h0h2 == singerProduct(h2, h0);
assert h0h2 == singerGen[2,3,0];
assert singerImage(h0h2) == yoneda(singerImage(h0), singerImage(h2));
assert singerImage(singerSq0(h0h2)) == extSq[0](singerImage(h0h2));
assert singerSq0(h0h2) == singerProduct(singerSq0(h0), singerSq0(h2));
assert cobarD(singerCobar(h0h2)) == zero[Cobar(3,5)];

let timesH2 = \x : Singer(1,0) => singerProduct(x, h2);
assert timesH2(h0) == h0h2;
assert timesH2(zero[Singer(1,0)]) == zero[Singer(2,3)];
show unit;
show h0h2;
show singerImage(h0h2);
show singerSq0(h0h2);
