let h0 = singerGen[1,0,0];
let h1 = singerGen[1,1,0];
let h2 = singerGen[1,3,0];

// A last trilinear change realizes either Ext class from one binary choice.
let z8 = zero[Ext(2,8)];
let h2sq = extgen[2,8,0];
assert singerRepairedClass(h0,h1,h2,h0) == h2sq;
singerQuarticDistribution(h0,h1,h2,h0);
show singerQuarticCount(z8,h0,h1,h2,h0);
show singerQuarticCount(h2sq,h0,h1,h2,h0);

// The initial binary homotopies must be repaired for this quartet.
let z10 = zero[Ext(2,10)];
singerQuarticDistribution(h2,h0,h2,h0);
show singerQuarticCount(z10,h2,h0,h2,h0);

// The raw quartic changes quadratically. Its trilinear quotient is constant.
singerQuarticDistribution(h0,h0,h2,h2);
show singerQuarticCount(z10,h0,h0,h2,h2);

// The lower linear equations are incompatible.
singerQuarticDistribution(h0,h1,h0,h0);
show singerQuarticCount(zero[Ext(2,5)],h0,h1,h0,h0);
