// The slots are the subsets of the three coordinate characters, in mask order.
let first = eabEulerZ[[0,1,2]]{1};
let second = eabEulerZ[[0,1,2]]{2};
let third = eabEulerZ[[0,1,2]]{4};
eabTwisted CubeTwist[0,1,2]{
    (0,0),(0,1),(0,2),(0,3),(0,4),(0,5),(0,6),(0,7)
}{
    (0,1,neg(neg(first))),(0,2,second),(0,4,third),
    (1,3,second),(1,5,third),(2,3,first),(2,6,third),
    (3,7,third),(4,5,first),(4,6,second),(5,7,second),(6,7,first)
};
eabTwDims[CubeTwist,0,7];
eabTwDims[CubeTwist,1,7];
eabTwDims[CubeTwist,2,7];
eabTwDims[CubeTwist,3,7];
let cubeGenerator = eabTwGen[CubeTwist,0,7,0];
let lift = eabTwRep(cubeGenerator);
assert eabTwClass(lift) == cubeGenerator;
assert eabTwD(lift) == zero[EAbTwCochain(CubeTwist,1,7)];
let seed = eabTwEmbed[CubeTwist,0,7,7](eabZTerm[[0,1,2],0,1]{0,0,0});
show eabTwD(seed);
assert eabTwD(eabTwD(seed)) == zero[EAbTwCochain(CubeTwist,2,7)];
show lift;
show eabTwComponent[7](lift);

// Two copies of the same sign line require a nonclosed higher entry.
let sameLine = eabEulerZ[[3]]{1};
let filler = eabZTerm[[3],0,1]{1};
assert eabZD(filler) == add(eabZCup(sameLine,sameLine),eabZCup(sameLine,sameLine));
eabTwisted FilledPair[3]{(0,0),(0,1),(0,1),(0,0)}{
    (0,1,sameLine),(0,2,sameLine),(1,3,sameLine),(2,3,sameLine),(0,3,neg(filler))
};
eabTwDims[FilledPair,0,1];
eabTwDims[FilledPair,2,1];

// Different shifts allow a degree-zero matrix entry and odd torsion.
let one = eabZTerm[[],0,1]{};
eabTwisted Triple[]{(1,0),(0,0)}{(0,1,add(one,add(one,one)))};
eabTwDims[Triple,1,0];
let a = eabTwGen[Triple,1,0,0];
let rep = eabTwRep(a);
let proof = eabTwWitness[Triple,1,0,0];
let boundary = add(rep,add(rep,rep));
assert eabTwD(proof) == boundary;
assert eabTwD(eabTwPrimitive(boundary)) == boundary;
assert add(a,add(a,a)) == zero[EAbTwH(Triple,1,0)];
let negator = \x : EAbTwH(Triple,1,0) => neg(x);
assert negator(a) == add(a,a);
eabTwWitness[Triple,1,0,0];
