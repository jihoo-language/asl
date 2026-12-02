// The ordered cochains retain their signs. Reduction mod 2 commutes with cup.
let a = eabEulerZ[[3,8]]{1};
let b = eabEulerZ[[3,8]]{2};
let ab = eabZCup(a,b);
let ba = eabZCup(b,a);
assert ab == eabZTerm[[3,8],3,1]{1,1};
assert ba == neg(ab);
assert eabZMod2(ab) == rvMul(eabZMod2(b),eabZMod2(a));
show ab;
show ba;

let c = eabEulerZ[[3,8]]{3};
let unit = eabEulerZ[[3,8]]{};
assert eabZCup(c,unit) == c;
assert eabZCup(unit,c) == c;
assert eabZCup(ab,c) == eabZCup(a,eabZCup(b,c));
assert eabZCup(ab,c) == eabEulerZ[[3,8]]{1,2,3};
let f = eabZTerm[[3,8],0,5]{1,0};
let g = eabZTerm[[3,8],2,-3]{1,0};
assert eabZD(eabZCup(f,g)) == add(eabZCup(eabZD(f),g),neg(eabZCup(f,eabZD(g))));

// The square of a closed odd-degree cochain has a nonzero swap boundary.
let line = eabEulerZ[[7]]{1};
let square = eabZCup(line,line);
let swap = eabCupSwapNull(line,line);
let commutator = add(square,square);
assert commutator == eabZTerm[[7],0,2]{2};
assert eabZD(swap) == commutator;
show swap;

let h = eabZClass(line);
let squareH = \u : EAbH([7],1,1) => eabHCup(u,u);
let h2 = squareH(h);
assert h2 == eabZClass(square);
assert h2 == eabHGen[[7],2,0,0];
assert add(h2,h2) == zero[EAbH([7],2,0)];
assert eabZClass(neg(square)) == h2;
assert eabHCup(eabZClass(a),eabZClass(b)) == eabHCup(eabZClass(b),eabZClass(a));
show h2;

// Independent shuffle computation of the rank-three integral Dickson Euler cochain.
let d12 = eabZCup(eabEulerZ[[0,1,2]]{1},eabEulerZ[[0,1,2]]{2});
let d34 = eabZCup(eabEulerZ[[0,1,2]]{3},eabEulerZ[[0,1,2]]{4});
let d56 = eabZCup(eabEulerZ[[0,1,2]]{5},eabEulerZ[[0,1,2]]{6});
let d567 = eabZCup(d56,eabEulerZ[[0,1,2]]{7});
let dickson = eabZCup(d12,eabZCup(d34,d567));
assert dickson == eabEulerZ[[0,1,2]]{1,2,3,4,5,6,7};
assert eabZCoeff{2,3,2}(dickson) == neg(rvCycloRat[1](rvCycloScale[2](rvCyclo[1,0])));
show eabZCoeff{2,3,2}(dickson);
