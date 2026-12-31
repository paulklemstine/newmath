// ============================================================================
// Berggren Lambda_AC N=2 acoustic stepped tube -- parametric OpenSCAD model
// ----------------------------------------------------------------------------
// Round 29 Track 5 (H5A).  Units: millimetres.
//
// Exact Lambda_AC N=2 layer fractions (round28_photonic_tmm.py,
// round28/track5-fractal-filter.md):
//   fractions = [1/5, 1/20, 1/12, 1/6, 1/10, 1/15, 1/3]   (sum = 1)
// Multiplying by total length 300 mm gives the layer lengths:
//   lengths_mm = [60, 15, 25, 50, 30, 20, 100]  (sum = 300 mm)
//
// Material assignment:
//   H = cyl (IFS {A,C} cylinders) = NARROW bore, inner radius  8 mm (D=16 mm)
//   L = gap (deleted B-branch gaps) = WIDE bore, inner radius 16 mm (D=32 mm)
//   Area ratio A_L/A_H = (16/8)^2 = 4; acoustic impedance ratio Z_L/Z_H = 1/4.
//
// Geometry: a single hollow stepped tube (through bore) with uniform wall
// thickness, constructed by rotate_extrude() of the exact axial wall profile.
// The bore is open at both ends; the outer surface steps at the same axial
// positions as the inner bore so wall thickness stays constant.
//
// Suggested export (with OpenSCAD installed):
//   openscad -o berggren_n2_acoustic_tube.stl berggren_n2_acoustic_tube.scad
// Suggested views: F6 render / F5 preview; set show_cutaway=true for a
// 180-degree half tube to inspect the stepped bore.
// ============================================================================

// ---------------------------- parameters -----------------------------------
$fn = 96;                       // circular resolution

wall_thickness   = 2.0;        // mm, constant wall thickness
narrow_radius   = 8.0;         // mm, H (cyl) inner radius  -> diameter 16 mm
wide_radius     = 16.0;        // mm, L (gap) inner radius  -> diameter 32 mm
total_length_mm = 300.0;       // mm, 30 cm prototype

// N=2 exact lengths in mm (fractions * 300 mm)
lengths_mm = [60.0, 15.0, 25.0, 50.0, 30.0, 20.0, 100.0];

// Inner radius of each layer (H=narrow, L=wide, alternating H L H L H L H)
inner_radii_mm = [
    narrow_radius, wide_radius, narrow_radius, wide_radius,
    narrow_radius, wide_radius, narrow_radius
];

show_cutaway = false;          // true -> 180-degree half tube
cutaway_angle = show_cutaway ? 180 : 360;

// ---------------------------- validations ---------------------------------
n_layers = len(lengths_mm);

assert(n_layers == 7, "Lambda_AC N=2 must have exactly 7 layers");
assert(len(inner_radii_mm) == n_layers,
       "inner_radii_mm must match lengths_mm");

// ---------------------------- helper functions ----------------------------
function sum_list(v, i = 0, acc = 0) =
    i >= len(v) ? acc : sum_list(v, i + 1, acc + v[i]);

// prefix_sums([l0,l1,...]) = [0, l0, l0+l1, ..., total]
function prefix_sums(v, i = 0, acc = 0) =
    i >= len(v) ? [acc]
                 : concat([acc], prefix_sums(v, i + 1, acc + v[i]));

// outer wall profile points [radius, z] from z=0 to z=L
function outer_pts(radii, zs, wall, i = 0) =
    i >= len(radii) ? []
    : concat([[radii[i] + wall, zs[i]],
              [radii[i] + wall, zs[i + 1]]],
             outer_pts(radii, zs, wall, i + 1));

// inner bore profile points [radius, z] from z=L back to z=0
function inner_pts(radii, zs, i) =
    i < 0 ? []
    : concat([[radii[i], zs[i + 1]],
              [radii[i], zs[i]]],
             inner_pts(radii, zs, i - 1));

// ---------------------------- derived geometry ----------------------------
zs = prefix_sums(lengths_mm);
total_length = sum_list(lengths_mm);
wall_profile = concat(
    outer_pts(inner_radii_mm, zs, wall_thickness, 0),
    inner_pts(inner_radii_mm, zs, n_layers - 1)
);

assert(abs(total_length - total_length_mm) < 1e-9,
       "Layer lengths must sum to total_length_mm (300 mm)");
assert(wall_thickness > 0, "wall_thickness must be positive");
assert(wide_radius == 2 * narrow_radius,
       "N=2 radius ratio must be 2 for area ratio 4");

echo(str("Berggren Lambda_AC N=2 acoustic tube"));
echo(str("layers = ", n_layers, " ; total length = ", total_length, " mm"));
echo(str("lengths_mm = ", lengths_mm));
echo(str("inner radii mm = ", inner_radii_mm));
echo(str("inner diameters mm = ",
         [for (i = [0 : n_layers - 1]) 2 * inner_radii_mm[i]]));
echo(str("area ratio A_L/A_H = ",
         (inner_radii_mm[1] * inner_radii_mm[1]) /
         (inner_radii_mm[0] * inner_radii_mm[0])));
echo(str("wall_thickness = ", wall_thickness, " mm ; max outer radius = ",
         wide_radius + wall_thickness, " mm"));
echo(str("cutaway_angle = ", cutaway_angle, " deg"));

// ---------------------------- model ----------------------------------------
module berggren_n2_tube() {
    rotate_extrude(angle = cutaway_angle, convexity = 10)
        polygon(points = wall_profile);
}

berggren_n2_tube();
