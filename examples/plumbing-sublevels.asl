plumbing A2{-2,-2}{{0,1}};
plumbSublevel[A2,1]{0,0};
plumbSublevel[A2,0]{2,0};
show plumbCorrection[A2]{2,0};

plumbing Odd{-3}{};
plumbSublevel[Odd,-4]{9};
plumbSublevel[Odd,-3]{9};
show plumbCorrection[Odd]{9};

plumbing E8{-2,-2,-2,-2,-2,-2,-2,-2}{{0,1},{1,2},{2,3},{3,4},{4,5},{5,6},{2,7}};
plumbSublevel[E8,1]{0,0,0,0,0,0,0,0};
show plumbCorrection[E8]{0,0,0,0,0,0,0,0};
