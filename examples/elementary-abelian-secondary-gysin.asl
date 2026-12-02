// Two independent sign lines. The first positive mixed coordinate is four.
eabKoszulPair Axes[2,9]{1}{2}(zero[EAbCochain([2,9],1,3)]);
let one = eabHGen[[2,9],0,0,0];
let two = add(one,one);
let three = add(one,two);
let four = add(two,two);
eabBiTransgression[Axes](one);
eabBiTransgression[Axes](two);
eabBiTransgression[Axes](four);
assert eabBiCanLift[Axes](one) == S.lo;
assert eabBiCanLift[Axes](two) == S.lo;
assert eabBiCanLift[Axes](three) == S.lo;
assert eabBiCanLift[Axes](four) == S.hi;
assert eabBiObstruction[Axes](two) == eabZClass(eabEulerZ[[2,9]]{3});
let a = eabBiTerm[Axes,0,3,0,1]{0,0};
let b = eabBiTerm[Axes,0,3,1,2]{0,0};
let c = eabBiTerm[Axes,0,3,2,2]{0,0};
let h = eabBiTerm[Axes,0,3,3,4]{0,0};
let cycle = add(add(a,b),add(c,h));
assert eabBiD(cycle) == zero[EAbBiCochain(Axes,1,3)];
assert eabBiLift[Axes](four) == eabBiClass(cycle);

// Both Euler cochains vanish. The declared filler supplies the obstruction.
eabKoszulPair EulerFill[4]{0,0}{0,1}(eabEulerZ[[4]]{1,1,1});
let unit = eabHGen[[4],0,0,0];
eabBiTransgression[EulerFill](unit);
assert eabBiCanLift[EulerFill](unit) == S.lo;
assert eabBiCanLift[EulerFill](add(unit,unit)) == S.hi;
let positive = eabZClass(eabEulerZ[[4]]{1});
assert eabBiObstruction[EulerFill](positive) == eabZClass(eabEulerZ[[4]]{1,1,1,1});
assert eabBiCanLift[EulerFill](positive) == S.lo;
eabKoszulPair Plain[4]{0}{0}(zero[EAbCochain([4],1,0)]);
let lift = \x : EAbH([4],1,1) => eabBiLift[Plain](x);
assert lift(positive) == eabBiClass(eabBiTerm[Plain,1,1,3,-1]{1});

// Multiplication by E sends a free degree-zero side generator to the target.
eabKoszulPair FreeSide[4]{1}{0}(zero[EAbCochain([4],1,1)]);
assert eabBiObstructionReduce[FreeSide](positive) == zero[EAbH([4],1,1)];
assert eabBiCanLift[FreeSide](add(unit,unit)) == S.hi;

// The first cup image changes the raw obstruction by x2^2.
let E = eabEulerZ[[2,9]]{1};
let F = eabEulerZ[[2,9]]{2,3};
eabKoszulPair Ind[2,9]{1}{2,3}(eabCupSwapNull(F,E));
let x2Squared = eabZClass(eabEulerZ[[2,9]]{1,1});
let x9Squared = eabZClass(eabEulerZ[[2,9]]{2,2});
assert eabBiObstruction[Ind](two) == x9Squared;
assert eabBiObstructionReduce[Ind](add(x2Squared,x9Squared)) == x9Squared;
assert eabBiObstructionReduce[Ind](x2Squared) == zero[EAbH([2,9],2,0)];
eabBiTransgression[Ind](two);

// A closed side cochain changes the raw obstruction to a boundary.
let both = eabEulerZ[[2,9]]{1,2};
let other = eabEulerZ[[2,9]]{2};
eabKoszulPair AdjustA[2,9]{1}{1,2}(eabCupSwapNull(both,E));
eabKoszulPair AdjustB[2,9]{2}{1,2}(eabCupSwapNull(both,other));
eabBiTransgression[AdjustA](two);
eabBiTransgression[AdjustB](two);
assert eabBiCanLift[AdjustA](two) == S.hi;
assert eabBiCanLift[AdjustB](two) == S.hi;
let adjusted = eabBiLift[AdjustB](two);
assert eabBiD(eabBiRep(adjusted)) == zero[EAbBiCochain(AdjustB,2,1)];
