eabEssential[[0,1,2],7,0];
eabEssential[[0,1,2],8,0];
eabEssential[[0,1,2],8,1];
eabEssential[[0,1,2],9,0];
eabEssential[[3,8],5,0];
eabEssential[[3,8],4,0];
eabEssential[[7],1,1];

// The product of all seven Euler classes generates the degree-seven kernel.
let e = eabZClass(eabEulerZ[[0,1,2]]{1,2,3,4,5,6,7});
assert e == eabEssentialGen[[0,1,2],7,0,0];
assert eabIsEssential(e) == S.hi;
assert eabDicksonQuotient(e) == rvmon[[0,1,2]]{0,0,0};
assert eabHPull[[1,2]]{0,1,2}(e) == zero[EAbH([1,2],7,0)];
assert eabHPull[[0,2]]{1,0,2}(e) == zero[EAbH([0,2],7,0)];
assert eabHPull[[1,2]]{1,1,2}(e) == zero[EAbH([1,2],7,0)];
assert eabHPull[[0,1]]{1,2,0}(e) == zero[EAbH([0,1],7,0)];
assert eabHPull[[1,2]]{2,1,2}(e) == zero[EAbH([1,2],7,0)];
assert eabHPull[[0,2]]{1,2,2}(e) == zero[EAbH([0,2],7,0)];
assert eabHPull[[1,2]]{3,1,2}(e) == zero[EAbH([1,2],7,0)];
eabEssentialWitness(e);

// In degree eight the twist by the first character permits quotient x0.
let twisted = eabEssentialGen[[0,1,2],8,1,0];
let chi = eabZClass(eabEulerZ[[0,1,2]]{1});
assert twisted == eabHCup(e,chi);
assert eabIsEssential(add(twisted,zero[EAbH([0,1,2],8,1)])) == S.hi;
let q = eabDicksonQuotient(twisted);
assert q == rvmon[[0,1,2]]{1,0,0};
assert rvMul(eabZMod2(eabZRep(e)),q) == eabZMod2(eabZRep(twisted));
assert eabDicksonQuotient(add(twisted,twisted)) == zero[RVPoly([0,1,2],1)];

// The rank-two kernel includes the sum of its two generators.
let a = eabEssentialGen[[3,8],5,0,0];
let b = eabEssentialGen[[3,8],5,0,1];
assert eabIsEssential(add(a,b)) == S.hi;
let dividePair = \v : EAbH([3,8],5,0) => eabDicksonQuotient(v);
assert dividePair(add(a,b)) == add(dividePair(a),dividePair(b));

// The hyperplane omitting x1 detects the degree-eight power of x0.
let power = eabZClass(eabZTerm[[0,1,2],0,1]{8,0,0});
assert eabIsEssential(power) == S.lo;
assert eabHPull[[0,2]]{1,0,2}(power) == eabZClass(eabZTerm[[0,2],0,1]{8,0});
eabEssentialWitness(power);

// Rank one has a single hyperplane, the point.
let rankOne = eabEssentialGen[[7],1,1,0];
let recognize = \v : EAbH([7],1,1) => eabIsEssential(v);
let divide = \v : EAbH([7],1,1) => eabDicksonQuotient(v);
assert recognize(rankOne) == S.hi;
assert divide(rankOne) == rvmon[[7]]{0};
assert divide(add(rankOne,rankOne)) == zero[RVPoly([7],0)];
eabEssentialWitness(rankOne);
