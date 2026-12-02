let h0 = singerGen[1,0,0];
let h1 = singerGen[1,1,0];
let h2 = singerGen[1,3,0];

assert singerRepairedCobar(h0,h1,h2,h0) == singerHigherCobar(h0,h1,h2,h0);
assert singerRepairedClass(h0,h1,h2,h0) == extgen[2,8,0];
singerRepairData(h0,h1,h0,h0);

assert singerSecondary(h2,h0,h2) == extgen[2,9,0];
assert singerSecondary(h2,h0,singerProduct(h2,h0)) == extgen[3,10,0];
singerRepairData(h2,h0,h2,h0);
let repaired = singerRepairedCobar(h2,h0,h2,h0);
let exact = add(add(cword{[1,3]},cword{[3,0,1]}), add(cword{[7,1]},cword{[10]}));
assert repaired == cobarD(exact);
assert cobarD(repaired) == zero[Cobar(3,10)];
assert extClass(repaired) == singerRepairedClass(h2,h0,h2,h0);

let vary = \z : Singer(1,3) => singerRepairedClass(h2,h0,z,h0);
assert vary(h2) == zero[Ext(2,10)];
assert vary(zero[Singer(1,3)]) == zero[Ext(2,10)];
