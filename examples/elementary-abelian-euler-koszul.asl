// Repeating one sign line produces the actual commutator 2 E cup E.
let line = eabEulerZ[[4]]{1};
let filling = eabCupSwapNull(line,line);
assert filling == eabZTerm[[4],0,1]{1};
assert eabZD(filling) == eabZTerm[[4],0,2]{2};
eabKoszulPair Repeated[4]{1}{1}(filling);
eabBiDims[Repeated,0,0];
eabBiDims[Repeated,1,0];
let mixed = eabBiTerm[Repeated,0,0,3,1]{0};
assert eabBiD(eabBiD(mixed)) == zero[EAbBiCochain(Repeated,2,0)];

// Independent sign lines need no filler.
eabKoszulPair AxisPair[2,9]{1}{2}(zero[EAbCochain([2,9],1,3)]);
eabBiDims[AxisPair,0,0];
eabBiDims[AxisPair,2,0];

// These two families each contain the trivial line. The Euler cochains
// vanish, but two valid choices for the secondary term give different groups.
eabKoszulPair ZeroFill[4]{0,0}{0,1}(zero[EAbCochain([4],3,1)]);
eabKoszulPair EulerFill[4]{0,0}{0,1}(eabEulerZ[[4]]{1,1,1});
eabBiDims[ZeroFill,3,0];
eabBiDims[EulerFill,3,0];
let torsion = eabBiGen[EulerFill,3,0,0];
assert eabBiClass(eabBiRep(torsion)) == torsion;
assert add(torsion,torsion) == zero[EAbBiH(EulerFill,3,0)];
eabBiWitness[EulerFill,3,0,0];

// An exact change of filler gives a different representative of the image.
let w = eabZTerm[[4],1,1]{2};
assert eabZD(w) == eabZTerm[[4],1,2]{3};
eabKoszulPair ExactShift[4]{0,0}{0,1}(eabZD(w));
let old = eabBiClass(eabBiTerm[ZeroFill,2,1,3,1]{0});
let shiftedRepresentative = add(
    eabBiTerm[ExactShift,2,1,3,1]{0},
    eabBiTerm[ExactShift,2,1,0,-1]{2}
);
assert eabBiD(shiftedRepresentative) == zero[EAbBiCochain(ExactShift,3,1)];
let shifted = eabBiGauge[ExactShift](old,w);
assert shifted == eabBiClass(shiftedRepresentative);
assert eabBiGauge[ZeroFill](shifted,neg(w)) == old;
show eabBiRep(shifted);

let change = \x : EAbBiH(ZeroFill,3,0) => eabBiGauge[ExactShift](x,w);
let reverse = \x : EAbBiH(ExactShift,3,0) => eabBiGauge[ZeroFill](x,neg(w));
assert (\x : EAbBiH(ZeroFill,3,0) => reverse(change(x)))
    == (\x : EAbBiH(ZeroFill,3,0) => x);
