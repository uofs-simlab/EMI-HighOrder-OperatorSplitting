// Create idealized 2D cells
//Dimensions all in micrometres

// Characteristic length for mesh
lca = 0.00015;

// Adjust to change the origin of the mesh
x0 = 0;
y0 = 0;

//Cells
Nx = 2;
Ny = 1;

// Dimensions of cell
l = 0.01; //cm  or 100 um
h = 0.0012; //cm or 12 um

// Space between cells
gap_x = 8e-4; // cm or 8 um
gap_y = 8e-4; // cm or 8 um

tab_frac_x = 2/3;
tab_frac_y = 0.6;

ec_x = 2e-4;// cm or 2 um
ec_y = 2e-4;// cm or 2 um


// Do not touch from here!
cell_id = 3;
gap_id = cell_id + Ny*Nx;

Px = {}; // Shared points in x
Lx = {}; // Shared lines in x
Py = {}; // Shared Points in 
Ly = {}; // Shared lines in y

For ny In {1:Ny}
  For nx In {1:Nx}
    //Create points
    tab_h = tab_frac_x * h;
    tab_w = tab_frac_y * l;
    px = -x0 + (nx - 1) * (l + gap_x);
    py = -y0 + (ny - 1) * (h + gap_y);
    p1 = newp; Point(p1) = {px, py, 0, lca};
    x2 = px;
    x1 = x2 - gap_x/2;
    y1 = py + (h - tab_h)/2;
    y2 = y1 + tab_h;
    p1l = newp; Point(p1l) = {x2, y1, 0, lca};
    If(nx==1)
      p3l = newp; Point(p3l) = {x1, y2, 0, lca};
      p2l = newp; Point(p2l) = {x1, y1, 0, lca};
    EndIf
    p4l = newp; Point(p4l) = {x2, y2, 0, lca};
    p2 = newp; Point(p2) = {px, py + h, 0, lca};
    x1 = px + (l - tab_w)/2;
    x2 = x1 + tab_w;
    y1 = py + h;
    y2 = y1 + gap_y/2;
    p1t = newp; Point(p1t) = {x1, y1, 0, lca};
    p2t = newp; Point(p2t) = {x1, y2, 0, lca};
    p3t = newp; Point(p3t) = {x2, y2, 0, lca};
    p4t = newp; Point(p4t) = {x2, y1, 0, lca};
    If(ny!=Ny)
      Py[] += {p2t, p3t};
    EndIf
    p3 = newp; Point(p3) = {px + l, py + h, 0, lca};
    x1 = px + l;
    x2 = x1 + gap_x/2;
    y1 = py + (h - tab_h)/2;
    y2 = y1 + tab_h;
    p1r = newp; Point(p1r) = {x1, y2, 0, lca};
    p2r = newp; Point(p2r) = {x2, y2, 0, lca};
    p3r = newp; Point(p3r) = {x2, y1, 0, lca};
    p4r = newp; Point(p4r) = {x1, y1, 0, lca};
    If(nx!=Nx)
      Px[] += {p2r, p3r};
    EndIf
    p4 = newp; Point(p4) = {px + l, py, 0, lca};
    x1 = px + (l - tab_w)/2;
    x2 = x1 + tab_w;
    y2 = py;
    y1 = y2 - gap_y/2;
    p1b = newp; Point(p1b) = {x2, y2, 0, lca};
    If(ny==1)
      p2b = newp; Point(p2b) = {x2, y1, 0, lca};
      p3b = newp; Point(p3b) = {x1, y1, 0, lca};
    EndIf
    p4b = newp; Point(p4b) = {x1, y2, 0, lca};

    // Create lines
    l1 = newl; Line(l1) = {p1, p1l};
    If(nx==1)
      l2 = newl; Line(l2) = {p1l, p2l};
      l3 = newl; Line(l3) = {p2l, p3l};
      l4 = newl; Line(l4) = {p3l, p4l};
    Else
      l2 = newl; Line(l2) = {p1l, Px[(ny-1)*2*(Nx-1)+2 * (nx - 2)+1]};
      l4 = newl; Line(l4) = {Px[(ny-1)*2*(Nx-1)+2 * (nx - 2)], p4l};
    EndIf
    l5 = newl; Line(l5) = {p4l, p2};
    l6 = newl; Line(l6) = {p2, p1t};
    l7 = newl; Line(l7) = {p1t, p2t};
    l8 = newl; Line(l8) = {p2t, p3t};
    If(ny!=Ny)
        Ly[] += {-l8};
    EndIf
    l9 = newl; Line(l9) = {p3t, p4t};
    l10 = newl; Line(l10) = {p4t, p3};
    l11 = newl; Line(l11) = {p3, p1r};
    l12 = newl; Line(l12) = {p1r, p2r};
    l13 = newl; Line(l13) = {p2r, p3r};
    If(nx!=Nx)
        Lx[] += {-l13};
    EndIf
    l14 = newl; Line(l14) = {p3r, p4r};
    l15 = newl; Line(l15) = {p4r, p4};
    l16 = newl; Line(l16) = {p4, p1b};
    If(ny==1)
      l17 = newl; Line(l17) = {p1b, p2b};
      l18 = newl; Line(l18) = {p2b, p3b};
      l19 = newl; Line(l19) = {p3b, p4b};
    Else
      l17 = newl; Line(l17) = {p1b, Py[(ny-2)*2*(Nx)+ 2 * (nx - 1)+1]};
      l19 = newl; Line(l19) = {Py[(ny-2)*2*(Nx)+ 2 * (nx - 1)], p4b};
    EndIf
    l20 = newl; Line(l20) = {p4b, p1};

    //Create intracelular spaces
    If(nx==1&&ny==1)
      c = newc; Curve Loop(c) = {
        l1,l2,l3,l4,l5,l6,l7,l8,l9,l10,l11,
        l12,l13,l14,l15,l16,l17,l18,l19,l20
      };
      If(Nx==1 && Ny==1)
        inn_l~{ny}[] = {l3,l4,l5,l6,l7};
        inn_t~{ny}[] = {l8,l9,l10,l11,l12};
        inn_r~{ny}[] = {l13,l14,l15,l16,l17};
        inn_b~{ny}[] = {l18,l19,l20,l1,l2};
      ElseIf(Nx!=1 && Ny==1)
        inn_l~{nx}[] = {l1,l2,l3,l4,l5,l6,l7};
        inn_t~{nx}[] = {l8,l9,l10,l11,l12};
        inn_b~{nx}[] = {l14,l15,l16,l17,l18,l19,l20};
      ElseIf(Nx==1 && Ny!=1)
        inn_l~{ny}[] = {l1,l2,l3,l4,l5,l6,l7};
        inn_r~{ny}[] = {l9,l10,l11,l12,l13};
        inn_b~{ny}[] = {l14,l15,l16,l17,l18,l19,l20};
      Else
        inn_l~{ny}[] = {l19,l20,l1,l2,l3,l4,l5,l6,l7};
        inn_b~{nx}[] = {l14,l15,l16,l17,l18};
        inn_inn~{nx}~{1}[] = {l12,l11,l10,l9};
      EndIf
    ElseIf(nx!=1 && ny==1)
      c = newc; Curve Loop(c) = {
        l1,l2,Lx[(ny-1)*(Nx-1)+nx-2],l4,l5,l6,l7,l8,l9,l10,l11,
        l12,l13,l14,l15,l16,l17,l18,l19,l20
        };
      If(Ny==1)
        If (nx!=Nx)
          inn_t~{nx}[] = {l4,l5,l6,l7,l8,l9,l10,l11,l12};
          inn_b~{nx}[] = {l14,l15,l16,l17,l18,l19,l20, l1, l2};
        Else
          inn_t~{nx}[] = {l4,l5,l6,l7,l8,l9,l10,l11,l12};
          inn_b~{nx}[] = {l14,l15,l16,l17,l18,l19,l20, l1, l2};
          inn_r~{1}[] = {l13};
        EndIf
      Else
        inn_b~{nx}[] = {l14,l15,l16,l17,l18,l19,l20,l1,l2};
        inn_inn~{nx-1}~{4}[] = {l4,l5,l6,l7};
        If (nx==Nx)
          inn_r~{ny}[] = {l9,l10,l11,l12,l13};
        Else
          inn_inn~{nx}~{1}[] = {l12,l11,l10,l9};
        EndIf
      EndIf
    ElseIf(nx==1 && ny!=1)
      c = newc; Curve Loop(c) = {
        l1,l2,l3,l4,l5,l6,l7,l8,l9,l10,l11,
        l12,l13,l14,l15,l16,l17,Ly[(ny-2)*Nx+nx-1],l19,l20
        };
      If (Nx==1)
        If (ny!=Ny)
          inn_l~{ny}[] = {l19,l20,l1,l2,l3,l4,l5,l6,l7};
          inn_r~{ny}[] = {l9,l10,l11,l12,l13,l14,l15,l16,l17};
        Else
          inn_l~{ny}[] = {l19,l20,l1,l2,l3,l4,l5,l6,l7};
          inn_r~{ny}[] = {l9,l10,l11,l12,l13,l14,l15,l16,l17};
          inn_t~{1}[] = {l8};
        EndIf
      Else
        inn_l~{ny}[] = {l19,l20,l1,l2,l3,l4,l5,l6,l7};
        inn_inn~{1+(Nx-1)*(ny-2)}~{2}[] = {l14,l15,l16,l17};
        If (ny==Ny)
          inn_t~{nx} = {l8,l9,l10,l11,l12};
        Else
          inn_inn~{1+(Nx-1)*(ny-1)}~{1}[] = {l12,l11,l10,l9};
        EndIf
      EndIf
    Else
      c = newc; Curve Loop(c) = {
        l1,l2,Lx[(ny-1)*(Nx-1)+nx-2],l4,l5,l6,l7,l8,l9,l10,l11,
        l12,l13,l14,l15,l16,l17,Ly[(ny-2)*Nx+nx-1],l19,l20
        };
      If (ny==Ny)
        inn_t~{nx} = {l4,l5,l6,l7,l8,l9,l10,l11,l12};
        inn_r~{ny}[] = {l13,l14,l15,l16,l17};
      Else
        inn_r~{ny}[] = {l9,l10,l11,l12,l13,l14,l15,l16,l17};
      EndIf
      If (nx==Nx && ny==Ny)
        inn_inn~{(nx-1)+(Nx-1)*(ny-2)}~{3}[] = {l19,l20,l1,l2};
      ElseIf(nx==Nx)
        inn_inn~{(nx-1)+(Nx-1)*(ny-2)}~{3}[] = {l19,l20,l1,l2};
        inn_inn~{(nx-1)+(Nx-1)*(ny-1)}~{4}[] = {l4,l5,l6,l7};
      ElseIf(ny==Ny)
        inn_inn~{(nx-1)+(Nx-1)*(ny-2)}~{3}[] = {l19,l20,l1,l2};
        inn_inn~{(nx)+(Nx-1)*(ny-2)}~{2}[] = {l14,l15,l16,l17};
      Else
        inn_inn~{(nx-1)+(Nx-1)*(ny-2)}~{3}[] = {l19,l20,l1,l2};
        inn_inn~{(nx-1)+(Nx-1)*(ny-1)}~{4}[] = {l4,l5,l6,l7};
        inn_inn~{(nx)+(Nx-1)*(ny-1)}~{1}[] = {l9,l10,l11,l12};
        inn_inn~{(nx)+(Nx-1)*(ny-2)}~{2}[] = {l14,l15,l16,l17};
      EndIf
    EndIf
    s = news; Plane Surface(s) = {c};
    Physical Surface(cell_id) = {s}; 

    // Create membranes and Gaps
    If(Nx==1 && Ny==1)
      Physical Curve(cell_id) = {
        l1,l2,l3,l4,l5,l6,l7,l8,l9,l10,l11,
        l12,l13,l14,l15,l16,l17,l18,l19,l20
      };
    ElseIf(Nx==1 && Ny>1)
      If(ny==1)
        Physical Curve(cell_id) = {
          l1,l2,l3,l4,l5,l6,l7,l9,l10,l11,
          l12,l13,l14,l15,l16,l17,l18,l19,l20
        };
        Physical Curve(gap_id) = {l8};
        gap_id+=1;
      ElseIf(ny==Ny)
        Physical Curve(cell_id) = {
          l1,l2,l3,l4,l5,l6,l7, l8,l9,l10,l11,
          l12,l13,l14,l15,l16,l17,l19,l20
        };
      Else
        Physical Curve(cell_id) = {
          l1,l2,l3,l4,l5,l6,l7,l9,l10,l11,
          l12,l13,l14,l15,l16,l17,l19,l20
        };
        Physical Curve(gap_id) = {l8};
        gap_id+=1;
      EndIf
    ElseIf(Nx>1 && Ny==1)
      If(nx==1)
        Physical Curve(cell_id) = {
          l1,l2,l3,l4,l5,l6,l7,l8,l9,l10,l11,
          l12,l14,l15,l16,l17,l18,l19,l20
        };
        Physical Curve(gap_id) = {l13};
        gap_id+=1;
      ElseIf(nx==Nx)
        Physical Curve(cell_id) = {
          l1,l2,l4,l5,l6,l7,l8,l9,l10,l11,
          l12,l13,l14,l15,l16,l17,l18,l19,l20
        };
      Else
        Physical Curve(cell_id) = {
          l1,l2,l4,l5,l6,l7,l8,l9,l10,l11,
          l12,l14,l15,l16,l17,l18,l19,l20
        };
        Physical Curve(gap_id) = {l13};
        gap_id+=1;
      EndIf
    Else
      If(nx==1 && ny==1)
        Physical Curve(cell_id) = {
          l1,l2,l3,l4,l5,l6,l7,l9,l10,l11,
          l12,l14,l15,l16,l17,l18,l19,l20
        };
      ElseIf(nx==Nx && Ny!=1 && ny==1)
        Physical Curve(cell_id) = {
          l1,l2,l4,l5,l6,l7,l9,l10,l11,
          l12,l13,l14,l15,l16,l17,l18,l19,l20
        };
      ElseIf(nx!=Nx && Ny!=1 && ny==1)
        Physical Curve(cell_id) = {
          l1,l2,l4,l5,l6,l7,l9,l10,l11,
          l12,l14,l15,l16,l17,l18,l19,l20
        };
      ElseIf(nx!=Nx && Ny!=1 && ny==Ny)
        Physical Curve(cell_id) = {
          l1,l2,l3,l4,l5,l6,l7,l8,l9,l10,l11,
          l12,l14,l15,l16,l17,l19,l20
        };
      ElseIf(ny==Ny && Nx!=1 && nx==1)
        Physical Curve(cell_id) = {
          l1,l2,l3,l4,l5,l6,l7,l8,l9,l10,l11,
          l12,l14,l15,l16,l17,l19,l20
        };
      ElseIf(ny!=Ny && Nx!=1 && nx==1)
        Physical Curve(cell_id) = {
          l1,l2,l3,l4,l5,l6,l7,l9,l10,l11,
          l12,l14,l15,l16,l17,l19,l20
        };
      ElseIf(ny!=Ny && Nx!=1 && nx==Nx)
        Physical Curve(cell_id) = {
          l1,l2,l4,l5,l6,l7,l9,l10,l11,
          l12,l13,l14,l15,l16,l17,l19,l20
        };
      ElseIf(nx==Nx && ny==Ny)
        Physical Curve(cell_id) = {
          l1,l2,l4,l5,l6,l7,l8,l9,l10,l11,
          l12,l13,l14,l15,l16,l17,l19,l20
        };
      Else
        Physical Curve(cell_id) = {
          l1,l2,l4,l5,l6,l7,l9,l10,l11,
          l12,l14,l15,l16,l17,l19,l20
        };
      EndIf
      If(ny==Ny && nx==Nx)
      ElseIf(nx==Nx)
        Physical Curve(gap_id) = {l8};
        gap_id += 1;
      ElseIf(ny==Ny)
        Physical Curve(gap_id) = {l13};
        gap_id += 1;
      Else
        Physical Curve(gap_id) = {l8};
        gap_id += 1;
        Physical Curve(gap_id) = {l13};
        gap_id += 1;
      EndIf

    EndIf
    cell_id += 1;
  EndFor
EndFor

//Extracelullar space
p1e = newp; Point(p1e) = {-gap_x/2-ec_x-x0, -gap_y/2-ec_y-y0, 0, lca};
p2e = newp; Point(p2e) = {-gap_x/2-ec_x-x0, gap_y*(Ny-1) + Ny*h + gap_y/2 + ec_y-y0, 0, lca};
p3e = newp; Point(p3e) = {gap_x*(Nx-1) + Nx*l + gap_x/2 + ec_x-x0, gap_y*(Ny-1) + Ny*h + gap_y/2 + ec_y-y0, 0, lca};
p4e = newp; Point(p4e) = {gap_x*(Nx-1) + Nx*l + gap_x/2 + ec_x-x0, -gap_y/2-ec_y-y0, 0, lca};
le1 = newl; Line(le1) = {p1e, p2e};
le2 = newl; Line(le2) = {p2e, p3e};
le3 = newl; Line(le3) = {p3e, p4e};
le4 = newl; Line(le4) = {p4e, p1e};
Physical Curve(1) = {le1, le3};
Physical Curve(2) = {le2, le4};

ce = newc; Curve Loop(ce) = {le1, le2, le3, le4};

inn_boundary = {};
For i In {1:Ny}
  inn_boundary += inn_l~{i}[];
EndFor
For i In {1:Nx}
  inn_boundary += inn_t~{i}[];
EndFor
For k In {1:Ny}
  i = Ny - k + 1;
  inn_boundary += inn_r~{i}[];
EndFor
For k In {1:Nx}
  i = Nx - k + 1;
  inn_boundary += inn_b~{i}[];
EndFor

cei=newc; Curve Loop(cei) = inn_boundary[];

holes_surfaces = {};
For k In {1:(Nx-1)*(Ny-1)}
  hole_inn~{k}=newc; Curve Loop(hole_inn~{k}) = {inn_inn~{k}~{1}[],inn_inn~{k}~{2}[], inn_inn~{k}~{3}[], inn_inn~{k}~{4}[]};
  hole_Sur~{k} = news; Plane Surface(hole_Sur~{k}) = {hole_inn~{k}};
  holes_surfaces[] += hole_Sur~{k};
EndFor

se = news; Plane Surface(se) = {ce, cei};
Physical Surface(1) = {se, holes_surfaces[]}; 
