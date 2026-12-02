// Tensor and Tor over Z from two two-term rank-zero complexes.
let one = eabZTerm[[],0,1]{};
let three = eabZTerm[[],0,3]{};
let five = eabZTerm[[],0,5]{};
let six = eabZTerm[[],0,6]{};
let ten = eabZTerm[[],0,10]{};
eabTwisted K6[]{(1,0),(0,0)}{(0,1,six)};
eabTwisted K10[]{(1,0),(0,0)}{(0,1,ten)};
eabTwExternal Tensor(K6,K10);
eabTwKunneth[Tensor,1,0];
eabTwKunneth[Tensor,2,0];

let z = eabTwTorCycle[Tensor,1,1,0,0,0];
let w = eabTwTorPrimitive[Tensor,1,1,0,0,0];
assert eabTwD(w) == add(z,z);
assert z == add(eabTwEmbed[Tensor,1,0,1](three),eabTwEmbed[Tensor,1,0,2](five));
assert eabTwClass(z) == eabTwTorClass[Tensor,1,1,0,0,0];
assert eabTwClass(z) == eabTwGen[Tensor,1,0,0];
show z;
show w;

let b = eabTwGen[K10,1,0,0];
let cross = \a : EAbTwH(K6,1,0) => eabTwCross[Tensor](a,b);
let a = eabTwGen[K6,1,0,0];
assert cross(a) == eabTwGen[Tensor,2,0,0];
assert cross(add(a,a)) == zero[EAbTwH(Tensor,2,0)];

// Adding a closed free cochain to the first primitive changes the chosen splitting.
eabTwisted Free6[]{(1,0),(0,0),(0,0)}{(0,1,six)};
eabTwExternal Mixed(Free6,K10);
eabTwKunneth[Mixed,1,0];
let x = eabTwEmbed[Free6,0,0,1](one);
let u = eabTwEmbed[Free6,0,0,2](one);
let y = eabTwEmbed[K10,0,0,1](one);
let canonical = eabTwTorClass[Mixed,1,1,0,0,0];
let shifted = eabTwTorClass[Mixed,1,1,0,0,0](add(x,u),y);
let tensorDelta = eabTwCross[Mixed](eabTwClass(eabTwEmbed[Free6,0,0,2](five)),b);
assert shifted == add(canonical,tensorDelta);
let shiftedCycle = eabTwTorCycle[Mixed,1,1,0,0,0](add(x,u),y);
let shiftedPrimitive = eabTwTorPrimitive[Mixed,1,1,0,0,0](add(x,u),y);
assert eabTwClass(shiftedCycle) == shifted;
assert eabTwD(shiftedPrimitive) == add(shiftedCycle,shiftedCycle);
show tensorDelta;

// The right shift contributes one sign. Moving label 2 past label 7 contributes another.
eabTwisted Left[7]{(0,0),(0,1)}{(0,1,eabEulerZ[[7]]{1})};
eabTwisted Right[2]{(1,0),(1,1)}{(0,1,eabEulerZ[[2]]{1})};
eabTwExternal Signed(Left,Right);
let l = eabTwEmbed[Left,1,0,0](eabZTerm[[7],0,1]{1});
let r = eabTwEmbed[Right,1,0,0](eabZTerm[[2],0,1]{0});
let dr = eabTwEmbed[Right,2,0,0](eabZTerm[[2],0,1]{1});
let lr = eabTwCross[Signed](l,r);
assert lr == eabTwEmbed[Signed,2,0,0](eabZTerm[[2,7],0,-1]{0,1});
assert eabTwCross[Signed](l,dr) == eabTwEmbed[Signed,3,0,0](eabZTerm[[2,7],0,1]{1,1});
assert eabTwD(lr) == add(eabTwCross[Signed](eabTwD(l),r),neg(eabTwCross[Signed](l,eabTwD(r))));
show lr;
