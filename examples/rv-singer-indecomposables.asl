let h0 = singerGen[1,0,0];
let h1 = singerGen[1,1,0];
let h0Square = singerProduct(h0,h0);
singerIndecomposables[2,0];
assert singerIndecomposable(h0Square) == zero[Singer(2,0)];
show singerIndecomposable(h0Square);

let c0 = singerGen[3,8,0];
let normal = \x : Singer(3,8) => singerIndecomposable(x);
singerIndecomposables[3,8];
assert normal(c0) == c0;
assert singerImage(normal(c0)) == extgen[3,11,0];
show normal(c0);

let product = singerProduct(h1,h0);
assert product == zero[Singer(2,1)];
let liftProduct = \x : Singer(1,1) => singerProductNull(x,h0);
let witness = liftProduct(h1);
assert cobarD(witness) == add(singerCobar(product),concat(singerCobar(h1),singerCobar(h0)));
assert witness == cword{[0,1]};
assert liftProduct(zero[Singer(1,1)]) == zero[Cobar(1,3)];
assert singerProductNull(singerGen[0,0,0],h1) == zero[Cobar(0,2)];
show witness;
