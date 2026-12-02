plumbing Ell{-2,-2,-2,-2,-3}{{0,1},{0,2},{0,3},{0,4}};
let two = rvCycloRat[1](rvCycloScale[2](rvCyclo[1,0]));

// The free quotient of the fourfold join is RP^3.
plumbBorelTransfer[Ell,4,0,3,1]{0,0,0,0,1};
let i = plumbBorelInclusionEntry[Ell,4,0,3,1,0,0]{0,0,0,0,1};
let t = plumbBorelTransferEntry[Ell,4,0,3,1,0,0]{0,0,0,0,1};
assert rvCycloQMul(i,t) == two;

// On the threefold join, J reverses the top orientation, and the sign
// twist yields a top transfer with the same product.
plumbBorelTransfer[Ell,3,0,2,-1]{0,0,0,0,1};
let twistedI = plumbBorelInclusionEntry[Ell,3,0,2,-1,0,0]{0,0,0,0,1};
let twistedT = plumbBorelTransferEntry[Ell,3,0,2,-1,0,0]{0,0,0,0,1};
assert rvCycloQMul(twistedI,twistedT) == two;

// The untwisted H0 transfer of a free orbit gives both vertices.
plumbBorelTransfer[Ell,1,0,0,1]{0,0,0,0,1};
let first = plumbBorelTransferEntry[Ell,1,0,0,1,0,0]{0,0,0,0,1};
let second = plumbBorelTransferEntry[Ell,1,0,0,1,1,0]{0,0,0,0,1};
assert add(first,second) == two;

plumbing Fixed{-2}{};
plumbBorelTransfer[Fixed,1,0,1,1]{0};
plumbBorelNormWitness[Fixed,1,0,1,1,0]{0};
plumbBorelTransfer[Fixed,1,0,0,-1]{0};
plumbBorelNormWitness[Fixed,1,0,0,-1,0]{0};
plumbBorelTransfer[Fixed,1,-1,0,1]{0};
