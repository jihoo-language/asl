let h0 = singerGen[1,0,0];
let h1 = singerGen[1,1,0];
let h2 = singerGen[1,3,0];
let zeroTarget = zero[Ext(2,8)];
singerQuarticWitness[0](zeroTarget,h0,h1,h2,h0);
let first = singerQuarticCobar[0](zeroTarget,h0,h1,h2,h0);
let baseline = singerRepairedCobar(h0,h1,h2,h0);
assert extClass(baseline) == extgen[2,8,0];
// The selected internal triple contributes an unmultiplied Ext cycle.
assert first == add(baseline,extRep(extgen[2,8,0]));
assert extClass(first) == zeroTarget;
assert cobarD(first) == zero[Cobar(3,8)];
assert cobarD(singerQuarticNull[0](zeroTarget,h0,h1,h2,h0)) == first;

let candidate = extgen[2,10,0];
assert singerRepairedClass(h2,h0,h2,h0) == zero[Ext(2,10)];
let choose = \c : Ext(2,10) => singerQuarticCobar[0](c,h2,h0,h2,h0);
let chosen = choose(candidate);
let alternate = singerQuarticCobar[1](candidate,h2,h0,h2,h0);
assert extClass(chosen) == candidate;
assert extClass(alternate) == candidate;
assert cobarD(chosen) == zero[Cobar(3,10)];
assert cobarD(alternate) == zero[Cobar(3,10)];
assert cobarD(singerQuarticNull[0](candidate,h2,h0,h2,h0)) == add(chosen,extRep(candidate));
assert cobarD(singerQuarticNull[1](candidate,h2,h0,h2,h0)) == add(alternate,extRep(candidate));
singerQuarticWitness[0](candidate,h2,h0,h2,h0);
singerQuarticWitness[1](candidate,h2,h0,h2,h0);
