/********************************************************************************
Project:      The Distributed Regression Model (DRM)
Filename:     Lbfgs.cpp
Developer:    Bernt Viggo Matheussen (Bernt.Viggo.Matheussen@aenergi.no)
Organization: Å Energi, www.ae.no

This software is released under the MIT license:
Copyright (c) <2027> <Å Energi, Bernt Viggo Matheussen>


Purpose:
Implements projected L-BFGS optimization for bounded calibration parameters.

********************************************************************************/

#include "Drm.h"

namespace {

// Inner product over the free variables only.
double DotFree(const vector<double> &a, const vector<double> &b, const vector<char> &free) {
	double s = 0.0;
	for(size_t i = 0; i < a.size(); i++) if(free[i]) s += a[i] * b[i];
	return s;
}

double Dot(const vector<double> &a, const vector<double> &b) {
	double s = 0.0;
	for(size_t i = 0; i < a.size(); i++) s += a[i] * b[i];
	return s;
}

bool GradientBlocked(double x, double g) {
	return (x <= 0.0 && g > 0.0) || (x >= 1.0 && g < 0.0);
}

void ReportGradient(const std::function<void(size_t, double, double, double, size_t)> &report,
	size_t number, double f, const vector<double> &x, const vector<double> &g) {
	if(!report) return;
	double pg_max = 0.0, pg_l2 = 0.0;
	size_t pg_index = x.size();
	bool finite = std::isfinite(f);
	for(size_t i = 0; i < x.size(); i++) {
		if(!std::isfinite(g[i])) finite = false;
		if(GradientBlocked(x[i], g[i])) continue;
		if(std::fabs(g[i]) > pg_max) {
			pg_max = std::fabs(g[i]);
			pg_index = i;
		}
		pg_l2 = std::hypot(pg_l2, g[i]);
	}
	if(!finite) {
		pg_max = pg_l2 = std::numeric_limits<double>::quiet_NaN();
		pg_index = x.size();
	}
	report(number, f, pg_max, pg_l2, pg_index);
}

} // namespace

//--------------------------------------------------------------------------------------------------
// Minimises F = -f. Variables sitting on a bound with the gradient pointing outwards are held fixed (the "free set" excludes them)
// and the L-BFGS direction is computed on the free variables. The step is shortened by backtracking along the projection of
// x + a*d on the box until the Armijo condition holds. Pairs with non-positive curvature are skipped, so the
// quasi-Newton matrix stays positive definite without a Wolfe line search.
LbfgsResult LbfgsMaximize01(const std::function<double(const vector<double>&, vector<double>&)> &fg, vector<double> &x,
	size_t max_iter, size_t memory, double gtol,
	const std::function<void(size_t, double, double, double, size_t)> &progress,
	const std::function<void(size_t, double, double, double, size_t)> &evaluation) {

	const size_t n = x.size();
	const double c1 = 1e-4;
	LbfgsResult res = {std::numeric_limits<double>::quiet_NaN(), 0, 0, ""};

	for(double &v : x) v = std::min(1.0, std::max(0.0, v));

	// Returns F = -f and the gradient of F. F is NaN if f or any gradient component is not finite.
	auto eval = [&](const vector<double> &p, vector<double> &gF) {
		res.evaluations++;
		double f = fg(p, gF);
		bool ok = std::isfinite(f);
		for(double &v : gF) { v = -v; if(!std::isfinite(v)) ok = false; }
		ReportGradient(evaluation, res.evaluations, f, p, gF);
		return ok ? -f : std::numeric_limits<double>::quiet_NaN();
	};

	vector<double> g(n), gn(n), xn(n), d(n), q(n);
	double F = eval(x, g);
	if(!std::isfinite(F)) {
		res.reason = "objective or gradient is not finite at the start point";
		return res;
	}
	res.f = -F;

	std::deque<vector<double>> S, Y;
	size_t n_stalled = 0;
	res.reason = "reached the maximum number of iterations";

	for(size_t it = 0; it < max_iter; it++) {

		// Free set and projected gradient
		vector<char> free(n);
		double pg = 0.0;
		for(size_t i = 0; i < n; i++) {
			free[i] = !GradientBlocked(x[i], g[i]);
			if(free[i]) pg = std::max(pg, std::fabs(g[i]));
		}
		if(pg < gtol) { res.reason = "projected gradient below LBFGS_GTOL"; break; }

		// Two-loop recursion restricted to the free variables
		const size_t m = S.size();
		vector<double> alpha(m, 0.0), rho(m, 0.0);
		vector<char> use(m, 0);
		for(size_t i = 0; i < n; i++) q[i] = free[i] ? g[i] : 0.0;
		double gamma = 1.0;
		bool have_gamma = false;
		for(size_t k = 0; k < m; k++) {
			double sy = DotFree(S[k], Y[k], free), ss = DotFree(S[k], S[k], free), yy = DotFree(Y[k], Y[k], free);
			use[k] = (ss > 0.0 && yy > 0.0 && sy > 1e-10 * std::sqrt(ss * yy));
			if(use[k]) { rho[k] = 1.0 / sy; gamma = sy / yy; have_gamma = true; }   // gamma ends up from the newest usable pair
		}
		for(size_t k = m; k-- > 0; ) {
			if(!use[k]) continue;
			alpha[k] = rho[k] * DotFree(S[k], q, free);
			for(size_t i = 0; i < n; i++) if(free[i]) q[i] -= alpha[k] * Y[k][i];
		}
		for(size_t i = 0; i < n; i++) q[i] *= gamma;
		for(size_t k = 0; k < m; k++) {
			if(!use[k]) continue;
			double beta = rho[k] * DotFree(Y[k], q, free);
			for(size_t i = 0; i < n; i++) if(free[i]) q[i] += S[k][i] * (alpha[k] - beta);
		}
		for(size_t i = 0; i < n; i++) d[i] = free[i] ? -q[i] : 0.0;

		bool steepest = !have_gamma;
		if(!(Dot(g, d) < 0.0)) {   // Not a descent direction: restart from steepest descent
			S.clear(); Y.clear();
			for(size_t i = 0; i < n; i++) d[i] = free[i] ? -g[i] : 0.0;
			steepest = true;
		}

		// Steepest descent has no scale: the first trial moves the largest variable by at most 0.1
		double a = 1.0;
		if(steepest) {
			double dmax = 0.0;
			for(size_t i = 0; i < n; i++) dmax = std::max(dmax, std::fabs(d[i]));
			a = dmax > 0.1 ? 0.1 / dmax : 1.0;
		}

		// Backtracking along the projection arc
		bool accepted = false;
		double Fn = F;
		for(int ls = 0; ls < 30; ls++, a *= 0.5) {
			double dec = 0.0;
			for(size_t i = 0; i < n; i++) {
				xn[i] = std::min(1.0, std::max(0.0, x[i] + a * d[i]));
				dec += g[i] * (xn[i] - x[i]);
			}
			if(!(dec < 0.0)) continue;
			Fn = eval(xn, gn);
			if(std::isfinite(Fn) && Fn <= F + c1 * dec) { accepted = true; break; }
		}

		if(!accepted) {
			if(!S.empty()) { S.clear(); Y.clear(); continue; }   // Retry once with steepest descent
			res.reason = "line search failed to find an improvement";
			break;
		}

		vector<double> s(n), y(n);
		for(size_t i = 0; i < n; i++) { s[i] = xn[i] - x[i]; y[i] = gn[i] - g[i]; }
		double sy = Dot(s, y);
		if(sy > 1e-10 * std::sqrt(Dot(s, s) * Dot(y, y))) {
			S.push_back(s); Y.push_back(y);
			if(S.size() > memory) { S.pop_front(); Y.pop_front(); }
		}

		double improvement = F - Fn;
		x = xn; g = gn; F = Fn;
		res.f = -F;
		res.iterations = it + 1;
		ReportGradient(progress, it + 1, res.f, x, g);

		n_stalled = (improvement < 1e-10 * (1.0 + std::fabs(F))) ? n_stalled + 1 : 0;
		if(n_stalled >= 3) { res.reason = "no further improvement of the objective"; break; }
	}

	return res;
}
