//+
Point(1) = {-3e-3, 0, 0, 1.0};
//+
Point(2) = {-3e-3, 8e-4, 0, 1.0};
//+
Point(3) = {-1e-3, 8e-4, 0, 1.0};
//+
Point(4) = {-1e-3, 4e-4, 0, 1.0};
//+
Point(5) = {0, 4e-4, 0, 1.0};
//+
Point(6) = {0, 8e-4, 0, 1.0};
//+
Point(7) = {5e-3, 8e-4, 0, 1.0};
//+
Point(8) = {5e-3, 0, 0, 1.0};
//+
Point(9) = {0, 0, 0, 1.0};
//+
Point(10) = {-1e-3, 0, 0, 1.0};
//+
Point(11) = {-3e-3, 4e-4, 0, 1.0};
//+
Point(12) = {5e-3, 4e-4, 0, 1.0};
//+
Line(1) = {1, 10};
//+
Line(2) = {10, 9};
//+
Line(3) = {9, 8};
//+
Line(4) = {11, 4};
//+
Line(5) = {4, 5};
//+
Line(6) = {5, 12};
//+
Line(7) = {2, 3};
//+
Line(8) = {6, 7};
//+
Line(9) = {1, 11};
//+
Line(10) = {11, 2};
//+
Line(11) = {10, 4};
//+
Line(12) = {4, 3};
//+
Line(13) = {9, 5};
//+
Line(14) = {5, 6};
//+
Line(15) = {8, 12};
//+
Line(16) = {12, 7};
//+
Curve Loop(1) = {7, -12, -4, 10};
//+
Plane Surface(1) = {1};
//+
Curve Loop(2) = {9, 4, -11, -1};
//+
Plane Surface(2) = {2};
//+
Curve Loop(3) = {2, 13, -5, -11};
//+
Plane Surface(3) = {3};
//+
Curve Loop(4) = {8, -16, -6, 14};
//+
Plane Surface(4) = {4};
//+
Curve Loop(5) = {3, 15, -6, -13};
//+
Plane Surface(5) = {5};
//+
Physical Curve("inlet", 17) = {10, 9};
//+
Physical Curve("outlet", 18) = {16, 15};
//+
Physical Curve("sides", 19) = {7, 1, 2, 3, 8};
//+
Physical Curve("wall", 20) = {12, 5, 14};
//+
Physical Surface("fluid", 21) = {1, 2, 3, 5, 4};
//+
Transfinite Curve {10, 9, 12, 11, 13, 14, 16, 15} = 40 Using Progression 1;
//+
Transfinite Curve {5, 2} = 100 Using Progression 1;
//+
Transfinite Curve {7, 4, 1} = 200 Using Progression 1;
//+
Transfinite Curve {8, 6, 3} = 600 Using Progression 1;
//+
Transfinite Surface {1} = {11, 4, 3, 2};
//+
Transfinite Surface {2} = {1, 10, 4, 11};
//+
Transfinite Surface {3} = {10, 9, 5, 4};
//+
Transfinite Surface {4} = {5, 12, 7, 6};
//+
Transfinite Surface {5} = {9, 8, 12, 5};
//+
Recombine Surface {1, 2, 3, 5, 4};
