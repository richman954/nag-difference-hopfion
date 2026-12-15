# Matching whole-ring motion

The new motion limits were set before computing the new ring-motion differences. The original S14 and S15 outcomes were known. The tolerances reuse the previously specified separation and velocity scales. They define a numerical comparability screen, not a physical law. No future event or transport measurement sets a threshold.

A pair must be on the same mesh. The caller verifies the common initial field and the applied energy independently. We check that sampled ring positions, J and separation coincide through 48, and that the inherited relative velocities agree through 47. Those velocities use centered differences, and their last check at 47 only needs samples through 48. Equal sampled histories do not suffice to identify a complete surrounding field.

The earlier full_history rule in earlygrid.py tests relative approach and transverse velocities, separation, mean log J level and its declining slope, and the two weakening-fraction histories. Whole-ring comparisons extend this screen with the following tests.

- At each time, the centroid is the length-weighted mean of the midpoints of the segments of the closed polygon. The largest Euclidean discrepancy between the two centroid paths must be at most 0.065.
- For time 1, the velocity uses a backward first difference. From 2 through 60 it uses (3 x[t] − 4 x[t−1] + x[t−2]) / 2. Centroid velocity discrepancies must have maximum norm and root mean square at most 0.010. The difference of the mean velocity vectors at times 52 through 60 must have norm at most 0.003.
- The unit tangent bisects the incoming and outgoing unit edge directions. Subtract the tangential velocity at each of the 240 ordered points. At a fixed time, weight each point by the mean of the two adjacent segment lengths divided by total length. Average these weights symmetrically across the two rings. The largest over time of the weighted root mean square difference in normal velocity vectors must be at most 0.010. Repeat after removing the centroid velocity from every point before projection. The root mean square difference of normal speed magnitudes is also reported.
- full_motion requires all of these tests. motion_ratio is the largest new mismatch divided by its limit. motion_tenth tightens each new limit by tenfold, retaining the original history screen.

These whole-ring scores use the common positive-transverse-ray origin and orientation of earlygrid.py. They compare ordered samples of regular closed curves. They are distinct from the detector transporting a particular arc, and they do not imply material parcel identity. The local velocity estimates and normals are discrete approximations. The energy check is separate. Conditioning on post-disturbance motion can remove part of a real response, so an association within matched pairs would not by itself establish causality.

Run python -B test_motion.py to check the centroid, deformations, prefix, mesh guard, cutoff and absence of lookahead in the new velocity estimator.
