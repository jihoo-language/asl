// Both blocks are separately removable. The mixed detector rules out a common shift.
singerJointGauge[3,6];
singerJointWitness[3,6];

// A slice admitting a common correction.
singerJointGauge[4,2];
singerJointWitness[4,2];

// On the diagonal the two shift terms cancel.
let h0 = singerGen[1,0,0];
assert singerSymmetryClass(h0,h0) == extgen[1,2,0];
singerJointGauge[2,0];
singerJointWitness[2,0];
