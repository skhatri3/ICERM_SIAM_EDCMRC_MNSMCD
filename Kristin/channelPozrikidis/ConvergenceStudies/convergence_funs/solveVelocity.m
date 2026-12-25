function U = solveVelocity(p, src, tgt, ep)

beta = zeros(size(src.y,1),1);
beta(src.idx_perm) = p.betaVal;

% Step 1: Compute forces on boundary
g = RegStokeslets2D_velocityto_gforce_permeable(src.y,src.y,...
    src.u, ep, p.mu, p.blob, src.idx_perm, beta, src.normals, src.wt);

% Step 2: Find velocity in permeable region
u = src.u;
u(src.idx_perm) = RegStokeslets2D_gtovelocity(src.y, g, src.y(src.idx_perm), ep, p.mu, p.blob, beta, src.normals, src.wt);

% Step 3: Use velocity from St+SD to find forces on boundary
f = RegStokeslets2D_velocitytoforce_KK(src.y, src.y, u, ep, p.mu, p.blob, src.wt);

% Step 4: Compute flow in the channel (St)
U = RegStokeslets2D_forcetovelocity(src.y, f, tgt, ep, p.mu, p.blob, src.wt);

end