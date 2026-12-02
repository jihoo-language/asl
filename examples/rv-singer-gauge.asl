// The middle (h0,h1,h0) class survives every binary change.
singerGauge[3,1];
singerGaugeWitness[3,1];

// Three ordered binary slots together remove a nonzero obstruction.
let h0 = singerGen[1,0,0];
let h2 = singerGen[1,3,0];
assert singerSecondary(h2,h0,h2) == extgen[2,9,0];
singerGauge[3,6];
singerGaugeWitness[3,6];

// The individual corrections cannot be chosen as one bilinear map.
singerGauge[4,6];
singerGaugeWitness[4,6];
