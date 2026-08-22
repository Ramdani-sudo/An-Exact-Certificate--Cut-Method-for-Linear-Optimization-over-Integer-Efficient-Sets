function Report=check_environment()
%CHECK_ENVIRONMENT Verify the definitive MATLAB-only solver environment.
    Report=struct();
    Report.MATLAB=version;
    Report.OptimizationToolbox=license('test','Optimization_Toolbox')~=0;
    Report.intlinprog=exist('intlinprog','file')==2;
    Report.linprog=exist('linprog','file')==2;
    if ~Report.OptimizationToolbox||~Report.intlinprog||~Report.linprog
        error('Optimization Toolbox with intlinprog and linprog is required.');
    end

    % Tiny exact MILP: max x1+x2, x1+2x2<=2, x integer >=0 -> (2,0), value 2.
    S=solve_ilp([1;1],1:2,[1 2],2,[],[],[0;0],[2;1],'max',10);
    Report.MILPStatus=S.status;Report.MILPObjective=S.objective;Report.MILPX=S.x;
    if ~S.is_optimal||abs(S.objective-2)>1e-9
        error('INTLINPROG backend self-test failed.');
    end

    % Tiny LP: min x1+x2, x1+x2>=1, x>=0 -> value 1.
    L=solve_lp([1;1],[-1 -1],-1,[],[],[0;0],[inf;inf],'min',10);
    Report.LPStatus=L.status;Report.LPObjective=L.objective;Report.LPX=L.x;
    if ~L.is_optimal||abs(L.objective-1)>1e-8
        error('LINPROG backend self-test failed.');
    end
    fprintf('MATLAB-only environment check: PASS\n');
    disp(Report);
end
