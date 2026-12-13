function export_test_vectors(L, filename)
%EXPORT_TEST_VECTORS  Save controller inputs and MATLAB outputs for C verification.
%   Columns: t, det, zR, zV, v_meas, a_meas, u, dhat, vrhat, mode
fid = fopen(filename, 'w');
fprintf(fid, 't,det,zR,zV,v_meas,a_meas,u,dhat,vrhat,mode\n');
for k = 1:numel(L.t)
    fprintf(fid, '%.17g,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%d\n', ...
        L.t(k), L.det(k), L.zR(k), L.zV(k), L.v_meas(k), L.a_meas(k), ...
        L.u(k), L.dhat(k), L.vrhat(k), L.mode(k));
end
fclose(fid);
end
