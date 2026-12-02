let one = eabZTerm[[],0,1]{};
let two = eabZTerm[[],0,2]{};
let four = eabZTerm[[],0,4]{};
let eight = eabZTerm[[],0,8]{};
let twelve = eabZTerm[[],0,12]{};

// These two filtrations have the same graded pieces, both of order two.
eabTwisted Split[]{(1,0),(1,0),(0,0),(0,0)}{(0,2,two),(1,3,two)};
eabTwisted Cyclic[]{(1,0),(1,0),(0,0),(0,0)}{(0,2,two),(1,3,two),(0,3,one)};
eabTwFiltration FS(Split){0,1,1,2};
eabTwFiltration FC(Cyclic){0,1,1,2};
eabTwAbutment[FS,1,0];
eabTwAbutment[FC,1,0];
let split = eabTwPageGen[FS,3,1,1,0,0];
let cyclic = eabTwPageGen[FC,3,1,1,0,0];
eabTwHiddenExtension(split);
eabTwHiddenExtension(cyclic);

let bz = eabTwHiddenRawLift(cyclic);
let az = eabTwHiddenLowerLift(cyclic);
let compare = eabTwHiddenCompareNull(cyclic);
assert eabTwD(compare) == add(add(bz,bz),neg(az));
let a = eabTwEmbed[Cyclic,1,0,0](one);
let b = eabTwEmbed[Cyclic,1,0,1](one);
let relation = add(a,add(b,b));
assert eabTwD(eabTwPrimitive(relation)) == relation;
let c = eabTwHiddenExtension(cyclic);
assert c == eabTwClass(bz);
let keep = \x : EAbTwH(Cyclic,1,0) => x;
assert keep(add(c,c)) == add(c,c);
assert add(add(c,c),add(c,c)) == zero[EAbTwH(Cyclic,1,0)];

// The upper lift can be infinite even when its graded order is two.
eabTwisted FreeAbutment[]{(1,0),(1,0),(0,0),(0,0)}{(1,3,two),(0,3,one)};
eabTwisted Correctable[]{(1,0),(1,0),(0,0),(0,0)}{(1,3,two),(0,3,two)};
eabTwFiltration FF(FreeAbutment){0,1,1,2};
eabTwFiltration FX(Correctable){0,1,1,2};
eabTwAbutment[FF,1,0];
eabTwAbutment[FX,1,0];
eabTwHiddenExtension(eabTwPageGen[FF,3,1,1,0,0]);
let x = eabTwPageGen[FX,3,1,1,0,0];
eabTwHiddenExtension(x);
let chosen = eabTwHiddenLift(x);
assert eabTwClass(chosen) == eabTwHiddenExtension(x);
assert eabTwPageClass[FX,3,1](chosen) == x;
assert eabTwD(eabTwHiddenOrderNull(x)) == add(chosen,chosen);

// Nontrivial modular correction in a lower cyclic group of order twelve.
eabTwisted Thick[]{(1,0),(1,0),(0,0),(0,0)}{(0,2,twelve),(1,3,eight),(0,3,four)};
eabTwisted ThickObstruction[]{(1,0),(1,0),(0,0),(0,0)}{(0,2,twelve),(1,3,eight),(0,3,two)};
eabTwFiltration FT(Thick){0,1,1,2};
eabTwFiltration FO(ThickObstruction){0,1,1,2};
eabTwAbutment[FT,1,0];
eabTwAbutment[FO,1,0];
eabTwHiddenExtension(eabTwPageGen[FT,3,1,1,0,0]);
eabTwHiddenExtension(eabTwPageGen[FO,3,1,1,0,0]);
