function scale = estimate_scale(M)

%%=====================================================================
%% Project:   Point Set Registration using Gaussian Mixture Model
%% Module:    $RCSfile: estimate_scale.m,v $
%% Language:  MATLAB
%% Author:    $Author: bing.jian $
%% Date:      $Date: 2008-11-13 16:34:29 -0500 (Thu, 13 Nov 2008) $
%% Version:   $Revision: 109 $
%%=====================================================================

[m,d] = size(M);
% det(C)^(1/(2d)) is the geometric mean of the standard deviations along
% the principal axes, so it scales linearly with M. cov(.,1) subtracts the
% mean and divides by m.
scale = power(det(cov(M, 1)), 1/(2*d));