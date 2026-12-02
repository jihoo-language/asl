// The two-vertex A2 plumbing has discriminant order three.
plumbing A2{-2,-2}{{0,1}};
plumbForm[A2];
plumbClass[A2]{0,0};
plumbClass[A2]{2,0};
plumbClass[A2]{-2,0};
plumbClass[A2]{-2,2}; // {2,0} + 2 Q {1,0}

let weight = plumbWeight[A2]{2,0}{1,-1};
let square = plumbSquare[A2]{2,0};
assert weight == rvCycloRat[1](rvCycloScale[2](rvCyclo[1,0]));
assert square == neg(rvCycloRat[3](rvCycloScale[8](rvCyclo[1,0])));
show weight;
show square;

// The parity condition uses the odd diagonal entry.
plumbing Odd{-3}{};
plumbForm[Odd];
plumbClass[Odd]{1};
plumbClass[Odd]{3};
show plumbWeight[Odd]{1}{-1};
show plumbSquare[Odd]{1};
