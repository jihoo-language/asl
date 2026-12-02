// For three variables, Kameko's dual changes the canonical representative.
let sourceThree = rvSingerCobar[[0,1,2],0,0];
let imageThree = rvSingerSq0Image[[0,1,2],0,0];
let nullThree = rvSingerSq0Null[[0,1,2],0,0];
let squaredThree = cCup[3](sourceThree,sourceThree);
assert imageThree == cword{[4],[1],[1]};
assert squaredThree == cword{[2],[2],[2]};
assert cobarD(nullThree) == add(imageThree,squaredThree);
assert extClass(imageThree) == extSq[0](extClass(sourceThree));
rvSingerSq0Data[[0,1,2],0,0];
show nullThree;

// For four variables, the target coinvariant space in degree four is zero.
let sourceFour = rvSingerCobar[[0,1,2,3],0,0];
let imageFour = rvSingerSq0Image[[0,1,2,3],0,0];
let nullFour = rvSingerSq0Null[[0,1,2,3],0,0];
let squaredFour = cCup[4](sourceFour,sourceFour);
assert imageFour == zero[Cobar(4,8)];
assert squaredFour == cword{[2],[2],[2],[2]};
assert cobarD(nullFour) == squaredFour;
assert extSq[0](extClass(sourceFour)) == zero[Ext(4,8)];
rvSingerSq0Data[[0,1,2,3],0,0];
show nullFour;

// A rank-one spike already gives the canonical word.
let spike = rvSingerCobar[[2],3,0];
assert rvSingerSq0Image[[2],3,0] == cCup[1](spike,spike);
assert rvSingerSq0Image[[2],3,0] == cword{[8]};
assert rvSingerSq0Null[[2],3,0] == zero[Cobar(0,8)];
rvSingerSq0Data[[2],3,0];
