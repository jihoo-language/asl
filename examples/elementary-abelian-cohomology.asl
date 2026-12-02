// The sign character gives the nonzero degree-one Bockstein.
eabHDims[[7],0,0];
eabHDims[[7],0,1];
eabHDims[[7],1,1];
let unit = rvmon[[7]]{0};
let sign = eabBockstein[1](unit);
assert sign == eabHGen[[7],1,1,0];
assert eabBockstein[0](unit) == zero[EAbH([7],1,0)];
let signCochain = eabBocksteinCochain[1](unit);
assert signCochain == eabZTerm[[7],1,1]{1};
assert eabZD(eabZPrimitive(add(signCochain,signCochain))) == add(signCochain,signCochain);
show sign;
show eabZRep(sign);

// Multiply the last six linear forms on the three selected axes.
let x = rvmon[[0,1,2]]{1,0,0};
let y = rvmon[[0,1,2]]{0,1,0};
let z = rvmon[[0,1,2]]{0,0,1};
let xy = add(x,y);
let xz = add(x,z);
let yz = add(y,z);
let xyz = add(x,yz);
let tail = rvMul(rvMul(rvMul(y,xy),rvMul(z,xz)),rvMul(yz,xyz));
let euler = eabEulerZ[[0,1,2]]{1,2,3,4,5,6,7};
assert eabZMod2(euler) == rvMul(x,tail);
// The coefficients of the full Euler class use the total twist 1 xor 1 = 0.
let beta = eabBocksteinCochain[0](tail);
assert eabZMod2(beta) == act(sq[1],tail);
let integralEuler = eabZClass(euler);
assert integralEuler == eabBockstein[0](tail);
// The actual cochains can differ by a boundary.
let difference = add(euler,neg(beta));
assert eabZD(eabZPrimitive(difference)) == difference;
eabHDims[[0,1,2],7,0];
show integralEuler;
