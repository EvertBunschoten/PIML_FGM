//+
Point(1) = {0, 0, 0, 1.0};
//+
Point(2) = {3e-2, 0, 0, 1.0};
//+
Point(3) = {3e-2, 5e-3, 0, 1.0};
//+
Point(4) = {0, 5e-3, 0, 1.0};
//+
Line(1) = {1, 2};
//+
Line(2) = {1, 4};
//+
Line(3) = {4, 3};
//+
Line(4) = {2, 3};
//+
Curve Loop(1) = {2, 3, -4, -1};
//+
Plane Surface(1) = {1};
//+
Physical Curve("inlet", 5) = {2};
//+
Physical Curve("outlet", 6) = {4};
//+
Physical Curve("sym_plane", 7) = {3};
//+
Physical Curve("wall", 8) = {1};
//+
Transfinite Curve {1, 3} = 300 Using Progression 1;
//+
Transfinite Curve {2, 4} = 100 Using Progression 1.03;
//+
Transfinite Surface {1} = {1, 2, 3, 4};
//+
Recombine Surface {1};
//+
Physical Surface("fluid", 9) = {1};
