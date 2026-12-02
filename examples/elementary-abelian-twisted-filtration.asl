// The summands are indexed by masks in ascending order. Each Euler edge removes one bit.
let x = eabEulerZ[[0,1,2]]{1};
let y = eabEulerZ[[0,1,2]]{2};
let z = eabEulerZ[[0,1,2]]{4};
eabTwisted EulerCube[0,1,2]{(0,0),(0,1),(0,2),(0,3),(0,4),(0,5),(0,6),(0,7)}{
    (0,1,x),(0,2,y),(2,3,x),(1,3,y),
    (0,4,z),(4,5,x),(1,5,z),(4,6,y),(2,6,z),
    (6,7,x),(5,7,y),(3,7,z)
};
eabTwFiltration CubeLevels(EulerCube){0,1,1,2,1,2,2,3};
eabTwTopProfile[CubeLevels,0,7];

let two = eabZClass(eabZTerm[[0,1,2],0,2]{0,0,0});
let four = eabZClass(eabZTerm[[0,1,2],0,4]{0,0,0});
let eight = eabZClass(eabZTerm[[0,1,2],0,8]{0,0,0});
assert eabTwTopSurvives[CubeLevels,2](two) == S.hi;
assert eabTwTopSurvives[CubeLevels,1](two) == S.lo;
assert eabTwTopProject(eabTwTopLift[CubeLevels,2](two)) == two;
assert eabTwTopSurvives[CubeLevels,1](four) == S.hi;
assert eabTwTopSurvives[CubeLevels,0](four) == S.lo;
eabTwTopWitness[CubeLevels](two);
eabTwTopWitness[CubeLevels](four);
eabTwTopWitness[CubeLevels](eight);

let atThree = eabTwTopLift[CubeLevels,3](eight);
let atTwo = eabTwTopLift[CubeLevels,2](eight);
let atOne = eabTwTopLift[CubeLevels,1](eight);
let atZero = eabTwTopLift[CubeLevels,0](eight);
assert eabTwTopProject(atThree) == eight;
assert eabTwTopProject(atTwo) == eight;
assert eabTwTopProject(atOne) == eight;
assert eabTwTopProject(atZero) == eight;
let sliceTwo = eabTwSliceRep(atTwo);
assert eabTwSliceComponent[3](sliceTwo) == eabZTerm[[0,1,2],4,4]{0,0,0};
assert eabTwSliceComponent[7](sliceTwo) == eabZTerm[[0,1,2],0,8]{0,0,0};
assert eabTwSliceClass(sliceTwo) == atTwo;
assert eabTwSliceD(sliceTwo) == zero[EAbTwSliceCochain(CubeLevels,2,1,7)];
assert add(atTwo,neg(atTwo)) == zero[EAbTwSliceH(CubeLevels,2,0,7)];
show sliceTwo;

let native = eabTwTotalLift[CubeLevels](eight);
assert native == eabTwGen[EulerCube,0,7,0];
let raw = eabTwRep(native);
assert eabTwComponent[0](raw) == eabZTerm[[0,1,2],7,1]{0,0,0};
assert eabTwComponent[1](raw) == eabZTerm[[0,1,2],6,2]{0,0,0};
assert eabTwComponent[2](raw) == eabZTerm[[0,1,2],5,2]{0,0,0};
assert eabTwComponent[3](raw) == eabZTerm[[0,1,2],4,4]{0,0,0};
assert eabTwComponent[4](raw) == eabZTerm[[0,1,2],3,2]{0,0,0};
assert eabTwComponent[5](raw) == eabZTerm[[0,1,2],2,4]{0,0,0};
assert eabTwComponent[6](raw) == eabZTerm[[0,1,2],1,4]{0,0,0};
assert eabTwComponent[7](raw) == eabZTerm[[0,1,2],0,8]{0,0,0};
assert eabTwD(raw) == zero[EAbTwCochain(EulerCube,1,7)];
assert eabTwClass(raw) == native;
show native;

// A degree-two order-two generator dies by multiplication with the sign Euler class.
eabTwisted TorsionEdge[5]{(0,1),(0,0)}{(0,1,eabEulerZ[[5]]{1})};
eabTwFiltration TorsionLevels(TorsionEdge){2,10};
let torsion = eabHGen[[5],2,0,0];
assert eabTwTopSurvives[TorsionLevels,3](torsion) == S.hi;
assert eabTwTopSurvives[TorsionLevels,2](torsion) == S.lo;
let finite = \h : EAbH([5],2,0) => eabTwTopProject(eabTwTopLift[TorsionLevels,10](h));
assert finite(torsion) == torsion;
let projectFinite = \h : EAbTwSliceH(TorsionLevels,10,2,0) => eabTwTopProject(h);
assert projectFinite(eabTwTopLift[TorsionLevels,10](torsion)) == torsion;
eabTwTopProfile[TorsionLevels,2,0];
eabTwTopWitness[TorsionLevels](torsion);

// A unit edge into a shifted free summand kills the whole free image.
eabTwisted Killer[]{(1,0),(0,0)}{(0,1,eabZTerm[[],0,1]{})};
eabTwFiltration ZeroEdge(Killer){0,2};
let unit = eabZClass(eabZTerm[[],0,1]{});
eabTwTopProfile[ZeroEdge,0,0];
eabTwTopWitness[ZeroEdge](unit);
assert eabTwTopSurvives[ZeroEdge,0](zero[EAbH([],0,0)]) == S.hi;

// The highest summand can have an interior index and numerically spaced levels.
eabTwisted Disjoint[]{(0,0),(0,0),(0,0)}{};
eabTwFiltration Unordered(Disjoint){4,9,2};
let interior = eabTwTopLift[Unordered,3](unit);
let interiorRep = eabTwSliceRep(interior);
assert eabTwSliceComponent[0](interiorRep) == zero[EAbCochain([],0,0)];
assert eabTwSliceComponent[1](interiorRep) == eabZTerm[[],0,1]{};
assert eabTwTopProject(interior) == unit;
