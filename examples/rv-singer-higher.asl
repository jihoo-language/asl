let h0 = singerGen[1,0,0];
let h1 = singerGen[1,1,0];
let h2 = singerGen[1,3,0];

let defect = add(concat(singerCobar(h0),singerCobar(h1)),singerCobar(singerProduct(h0,h1)));
assert singerHigherCobar(h0,h1) == defect;
assert singerHigherNull(h0,h1) == extPrimitive(defect);
assert singerHigherNull(h0,h1) == singerProductNull(h0,h1);
assert singerHigherNull(h2,h0) == singerProductNull(h2,h0);
assert singerHigherCobar(h0,h1,h2) == singerAssociator(h0,h1,h2);
assert singerHigherClass(h0,h1,h2) == singerSecondary(h0,h1,h2);
assert singerHigherNull(h0,h1,h2) == singerCoherenceNull(h0,h1,h2);

let fourth = singerHigherCobar(h0,h1,h2,h0);
let fourthClass = singerHigherClass(h0,h1,h2,h0);
let h2Square = yoneda(singerImage(h2),singerImage(h2));
assert cobarD(fourth) == zero[Cobar(3,8)];
assert extClass(fourth) == fourthClass;
assert fourthClass == h2Square;
assert fourthClass == extgen[2,8,0];
assert singerHigherClass(h0,h2,h0,h1) == fourthClass;
let varyingFirst = \x : Singer(1,0) => singerHigherClass(x,h1,h2,h0);
assert varyingFirst(h0) == fourthClass;
assert varyingFirst(zero[Singer(1,0)]) == zero[Ext(2,8)];
show fourthClass;

let fifth = singerHigherCobar(h0,h2,h0,h0,h1);
let fifthNull = singerHigherNull(h0,h2,h0,h0,h1);
assert cobarD(fifth) == zero[Cobar(3,9)];
assert cobarD(fifthNull) == fifth;
assert fifthNull == add(cword{[2,0,1]},cword{[0,3]});
assert singerHigherClass(h0,h2,h0,h0,h1) == zero[Ext(2,9)];
assert singerHigherCobar(h0,h0,h0,h0,h0,h0,h0,h0) == zero[Cobar(2,8)];
show fifthNull;
