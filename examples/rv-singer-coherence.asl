let h0 = singerGen[1,0,0];
let h1 = singerGen[1,1,0];
let h2 = singerGen[1,3,0];
assert singerProduct(h0,h1) == zero[Singer(2,1)];
assert singerProduct(h1,h0) == zero[Singer(2,1)];

// The chosen representative of <h0,h1,h0> has Ext class h1^2.
let associate = \a : Singer(1,0) => \b : Singer(1,1) => \c : Singer(1,0) => singerAssociator(a,b,c);
let triple = associate(h0)(h1)(h0);
assert triple == add(cword{[0,1],[1]},add(cword{[1],[0,1]},cword{[3],[1]}));
assert cobarD(triple) == zero[Cobar(3,4)];
assert add(triple,cobarD(cword{[1,1]})) == cword{[2],[2]};
let secondary = singerSecondary(h0,h1,h0);
assert secondary == yoneda(singerImage(h1),singerImage(h1));
assert secondary == extgen[2,4,0];
show secondary;

// <h0,h1,h2> has a nonzero cobar representative with a primitive.
let exact = singerAssociator(h0,h1,h2);
assert singerProduct(h1,h2) == zero[Singer(2,4)];
assert exact == add(cword{[0,1],[4]},add(cword{[1],[0,2]},add(cword{[1],[6]},cword{[3],[4]})));
assert singerSecondary(h0,h1,h2) == zero[Ext(2,7)];
let witness = singerCoherenceNull(h0,h1,h2);
assert witness == add(cword{[0,0,1]},add(cword{[1,2]},add(cword{[4,1]},cword{[7]})));
assert cobarD(witness) == exact;
show witness;

// The reversed tuple uses a different cobar representative. This is also
// the associator on (h2,h0,h1), whose first adjacent product is nonzero.
let reversed = singerAssociator(h2,h1,h0);
assert reversed == add(cword{[0,2],[1]},cword{[4],[0,1]});
assert singerCoherenceNull(h2,h1,h0) == cword{[0,0,1]};
assert singerProduct(h2,h0) == singerGen[2,3,0];
assert singerAssociator(h2,h0,h1) == reversed;
assert reversed == add(
    add(singerProductNull(singerProduct(h2,h0),h1),singerProductNull(h2,singerProduct(h0,h1))),
    add(concat(singerProductNull(h2,h0),singerCobar(h1)),concat(singerCobar(h2),singerProductNull(h0,h1)))
);
assert singerCoherenceNull(h2,h0,h1) == cword{[0,0,1]};

assert singerAssociator(add(h0,h0),h1,h0) == add(triple,triple);
assert singerAssociator(h0,zero[Singer(1,1)],h0) == zero[Cobar(2,4)];
assert singerSecondary(h0,h1,zero[Singer(1,0)]) == zero[Ext(2,4)];
assert singerCoherenceNull(h0,h1,zero[Singer(1,0)]) == zero[Cobar(1,4)];
