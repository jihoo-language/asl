let h0 = singerGen[1,0,0];
let h1 = singerGen[1,1,0];
let h2 = singerGen[1,3,0];
let a = singerProduct(h0,h0);
let b = singerProduct(h1,h1);

assert singerCommutator(h0,h0) == cword{[2]};
assert singerSymmetryClass(h0,h0) == singerImage(h1);
assert singerSymmetryClass(h1,h1) == singerImage(h2);
show singerSymmetryClass(h0,h0);

let exact = singerCommutator(h0,a);
let lift = singerSymmetryNull(h0,a);
assert exact == add(cword{[2],[1]},cword{[1],[2]});
assert cobarD(lift) == exact;
assert lift == cword{[3]};
assert singerSymmetryClass(h0,a) == zero[Ext(2,3)];
let liftFirst = \x : Singer(1,0) => singerSymmetryNull(x,a);
assert liftFirst(h0) == lift;
assert liftFirst(zero[Singer(1,0)]) == zero[Cobar(1,3)];
show lift;

assert singerProduct(a,b) == singerProduct(b,a);
let ab = singerCommutator(a,b);
let ba = singerCommutator(b,a);
let homotopies = add(singerProductNull(a,b),singerProductNull(b,a));
assert ab == add(homotopies,cCup[1](singerCobar(a),singerCobar(b)));
assert cobarD(ab) == zero[Cobar(4,6)];
let swap = singerSwapHomotopy(a,b);
assert swap == cCup[2](singerCobar(a),singerCobar(b));
assert swap == cword{[3],[3]};
assert cobarD(swap) == add(ab,ba);
assert singerSymmetryClass(a,b) == singerSymmetryClass(b,a);
show swap;

let h0h2 = singerProduct(h0,h2);
let higherDiagonal = singerSymmetryClass(h0h2,h0h2);
assert higherDiagonal == extSq[1](singerImage(h0h2));
assert higherDiagonal == extgen[3,10,0];
show higherDiagonal;
