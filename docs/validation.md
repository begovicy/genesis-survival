# Numerical verification

For four observations at times 1, 2, 3, 4 with events 1, 0, 1, 1, risk sets are 4, 3, 2, 1 and survival is 0.75, 0.75, 0.375, 0. Median is 3. The restricted mean through time 4 is 1 + 0.75 + 0.75 + 0.375 = 2.875.

Greenwood variance is S(t)^2 times the sum of d/[n(n-d)] over event times before or at t when survival is nonzero. Confidence limits use the standard normal 97.5th percentile on the log(-log(S)) scale and invert the transform. At survival 0 or 1, the reported interval is null; variance is set to zero by convention, not a declaration of certainty.

Tests check ties, censoring, risk sets, exact hand calculations, time zero, invalid input and order invariance. These are internal verification tests only. A future release should compare against independently maintained statistical libraries and evaluate coverage by simulation.
