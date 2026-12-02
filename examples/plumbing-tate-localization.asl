plumbing Ell{-2,-2,-2,-2,-3}{{0,1},{0,2},{0,3},{0,4}};
plumbing Line{-2}{};

// The diagonal action on this two-fold join is free. The correction for edge
// 6 has both an edge at resolution degree 0 and a vertex at degree 1.
plumbTateLocalization[Ell,2,0,0,1]{0,0,0,0,1};
plumbTateContract[Ell,2,0,0,1,6]{0,0,0,0,1};

// In the three-fold join the correction for cell 22 also has a nonzero
// second-order term at the vertex.
plumbTateContract[Ell,3,0,0,1,22]{0,0,0,0,1};

// The reflected interval [-1,1] retracts to its central vertex. The free
// edge at the right has retraction equal to that vertex in total degree 0.
plumbTateLocalization[Line,1,1,1,1]{0};
plumbTateContract[Line,1,1,0,1,4]{0};

// This reflection fixes the midpoint of [0,1]. The core is the edge and its
// endpoints. The sign twist gives one copy of Z/2 in even total degrees.
plumbTateLocalization[Line,1,0,0,-1]{2};
plumbTateContract[Line,1,0,-170141183460469231731687303715884105728,-1,2]{2};
