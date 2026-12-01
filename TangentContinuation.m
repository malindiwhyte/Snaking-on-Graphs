function [bd,sol] = TangentContinuation(fhandle,u0,pars,icp,ds,nmx,comp_to_plot)

	%% Initialize variables
	ndim = size(u0,1);
	bd = zeros(nmx,3);
	sol = zeros(nmx,ndim);
	v1 = zeros(ndim+1,1);
	tang = zeros(ndim+1,1);

	%% Options to the nonlinear solver
	opts = optimset('Display','off', 'Jacobian','on', ...
		'TolFun',1e-10, 'TolX',1e-10);

	%% Converge initial guess
	v1(ndim+1) = pars(icp);
	v1(1:ndim) = fsolve( @(u) fhandle(u,pars), u0, opts);
	if comp_to_plot == 0
		bd(1,:)  = [1 v1(ndim+1) norm(v1(1:ndim))];
	else
		bd(1,:)  = [1 v1(ndim+1) v1(comp_to_plot)];
	end
	sol(1,:) = v1(1:ndim)';

	% fprintf('%9s %14s %16s\n','STEP','PAR','2-NORM');
	% fprintf('%9d %14.4e %16.4e\n',bd(1,:));

	%% Predictor
	tang(ndim+1) = sign(ds);
	ds = abs(ds);
	[v, tang] = Predictor(v1, pars, tang);

	%% Continuation
	for n = 2:nmx
		% Corrector
		[v,~,exitflag,~] = fsolve( @(v) Corrector(v, v1, tang), v, opts );
		if exitflag<=0
			fprintf('%9d %14.4e %16.4e %2d\n', bd(n,:), exitflag);
		end

		% Book-keeping
		if comp_to_plot == 0
			bd(n,:)  = [n v(ndim+1) norm(v(1:ndim))];
		else
			bd(n,:)  = [n v(ndim+1) v(comp_to_plot)];
		end
		sol(n,:) = v(1:ndim)';
		v1 = v;
		%fprintf('%9d %14.4e %16.4e\n',bd(n,:));

		% Predictor
		[v, tang] = Predictor(v1, pars, tang);
	end

	function [v, tang] = Predictor(v1, pars, tang)
		pars(icp) = v1(ndim+1);
		[F,DFDU,DFDP] = fhandle(v1(1:ndim), pars);
		tang1 = null(full([DFDU, DFDP(:,icp)]));
		tang = sign(tang'*tang1)*tang1;
		v = v1 + ds*tang;
	end

	function [G,DG] = Corrector(v, v1, tang)
		% Compute F
		pars(icp) = v(ndim+1);
		F = fhandle(v(1:ndim),pars);

		% Extended system
		G = [F; tang'*(v-v1) - ds];
		if nargout > 1
			[F,DFDU,DFDP] = fhandle(v(1:ndim), pars);
			DG = [DFDU, DFDP(:,icp); tang'];
		end
	end
end
