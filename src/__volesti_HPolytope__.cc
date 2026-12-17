/*
  Copyright (C) 2026 Vissarion Fisikopoulos

  This file is part of the ovolesti package for GNU Octave.

  This program is free software; you can redistribute it and/or modify it under
  the terms of the GNU General Public License as published by the Free Software
  Foundation; either version 3 of the License, or (at your option) any later
  version.

  This program is distributed in the hope that it will be useful, but WITHOUT
  ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
  FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more
  details.

  You should have received a copy of the GNU General Public License along with
  this program; if not, see <http://www.gnu.org/licenses/>.
*/

#include <octave/oct.h>
#include <string>
#include <list>
#include <cmath>
#include <new>
#include <stdexcept>

using namespace std;

// Let Ctrl-C interrupt volesti's random walks: they call this hook once per
// step, and octave_quit throws octave::interrupt_exception when an interrupt
// is pending.  It must be defined before any volesti header is included.
#define VOLESTI_CHECK_INTERRUPT() octave_quit ()

#include <Eigen/Eigen>

#include "cartesian_geom/cartesian_kernel.h"
#include "convex_bodies/hpolytope.h"
#include "sampling/random_point_generators.hpp"
#include "random_walks/uniform_cdhr_walk.hpp"
#include "random_walks/uniform_rdhr_walk.hpp"
#include "random_walks/uniform_ball_walk.hpp"
#include "random_walks/uniform_accelerated_billiard_walk.hpp"
#include "random_walks/uniform_dikin_walk.hpp"
#include "random_walks/uniform_vaidya_walk.hpp"
#include "random_walks/uniform_john_walk.hpp"
#include "random_walks/gaussian_cdhr_walk.hpp"
#include "random_walks/gaussian_rdhr_walk.hpp"
#include "random_walks/gaussian_ball_walk.hpp"
#include "random_walks/gaussian_hamiltonian_monte_carlo_exact_walk.hpp"
#include "random_walks/exponential_hamiltonian_monte_carlo_exact_walk.hpp"
#include "volume/volume_sequence_of_balls.hpp"
#include "volume/volume_cooling_balls.hpp"
#include "volume/volume_cooling_gaussians.hpp"
#include "generators/boost_random_number_generator.hpp"


typedef Cartesian<double>                 Kernel;
typedef Kernel::Point                     Point;
typedef HPolytope<Point>                  HPoly;
typedef BoostRandomNumberGenerator
        <boost::mt19937, double>          RNG;


// ---------------------------------------------------------------------------
//  Helpers
// ---------------------------------------------------------------------------

// Convert an octave (m × d) double matrix to an Eigen dense matrix.
static Eigen::MatrixXd
oct_to_eigen_matrix (const Matrix &m)
{
  octave_idx_type rows = m.rows ();
  octave_idx_type cols = m.columns ();
  Eigen::MatrixXd E (rows, cols);
  for (octave_idx_type j = 0; j < cols; ++j)
    for (octave_idx_type i = 0; i < rows; ++i)
      E (i, j) = m(i, j);
  return E;
}

// Convert an octave column vector to an Eigen vector.
static Eigen::VectorXd
oct_to_eigen_vector (const Matrix &v)
{
  octave_idx_type n = v.numel ();
  Eigen::VectorXd E (n);
  for (octave_idx_type i = 0; i < n; ++i)
    E (i) = v(i);
  return E;
}

// Convert an Eigen vector to a Point (volesti).
static Point
eigen_to_point (const Eigen::VectorXd &v)
{
  return Point (v);
}

// Convert a list of volesti Points to a (d × N) octave matrix.
static Matrix
point_list_to_matrix (const list<Point> &randPoints)
{
  if (randPoints.empty ())
    return Matrix (0, 0);

  unsigned int d = randPoints.front ().dimension ();
  Matrix M (d, randPoints.size ());
  octave_idx_type col = 0;
  for (const auto &pt : randPoints)
    {
      for (unsigned int i = 0; i < d; ++i)
        M(i, col) = pt[i];
      ++col;
    }
  return M;
}


// volesti reports a failed inner-ball computation with a negative radius.
// HPolytope.m rejects empty, flat and unbounded polytopes first, so this only
// fires on numerically hard inputs.
static void
compute_inner_ball (HPoly &P, const char *scope)
{
  if (P.ComputeInnerBall ().second < 0)
    error ("%s: unable to compute an interior point of the polytope.", scope);
}


// ---------------------------------------------------------------------------
//  Method dispatchers
// ---------------------------------------------------------------------------

// The burn-in-then-sample loop of volesti's sampling/sampling.hpp, which
// cannot be included: its CRHMC part needs Eigen's unsupported modules.
// APPLY (k) appends k points of the walk to PTS, continuing from the current
// point; as in volesti, each call builds a new walk object.
template <typename Apply>
static void
burn_in_and_sample (Apply apply, unsigned int nburns,
                    unsigned int num_points, list<Point> &pts)
{
  if (nburns > 0)
    {
      apply (nburns);
      pts.clear ();
    }
  apply (num_points);
}

// Uniform distribution.  PARAMS holds the walk's parameters, if it has any.
template <typename WalkType, typename... Params>
static void
sample_uniform (HPoly &P, Point &p, RNG &rng, unsigned int walk_len,
                unsigned int nburns, unsigned int num_points,
                list<Point> &pts, const Params &...params)
{
  typedef RandomPointGenerator
          <typename WalkType::template Walk<HPoly, RNG>> Generator;
  PushBackWalkPolicy policy;
  burn_in_and_sample ([&] (unsigned int k)
                      {
                        Generator::apply (P, p, k, walk_len, pts, policy,
                                          rng, params...);
                      }, nburns, num_points, pts);
}

// Spherical Gaussian exp (-a ||x||^2): the mode is at the origin.
template <typename WalkType, typename... Params>
static void
sample_gaussian (HPoly &P, Point &p, RNG &rng, double a,
                 unsigned int walk_len, unsigned int nburns,
                 unsigned int num_points, list<Point> &pts,
                 const Params &...params)
{
  typedef GaussianRandomPointGenerator
          <typename WalkType::template Walk<HPoly, RNG>> Generator;
  PushBackWalkPolicy policy;
  burn_in_and_sample ([&] (unsigned int k)
                      {
                        Generator::apply (P, p, a, k, walk_len, pts, policy,
                                          rng, params...);
                      }, nburns, num_points, pts);
}

// Exponential exp (-c' x / T).
template <typename WalkType, typename Params>
static void
sample_exponential (HPoly &P, Point &p, RNG &rng, const Point &c, double T,
                    unsigned int walk_len, unsigned int nburns,
                    unsigned int num_points, list<Point> &pts,
                    const Params &params)
{
  typedef ExponentialRandomPointGenerator
          <typename WalkType::template Walk<HPoly, RNG>> Generator;
  PushBackWalkPolicy policy;
  burn_in_and_sample ([&] (unsigned int k)
                      {
                        Generator::apply (P, p, c, T, k, walk_len, pts,
                                          policy, rng, params);
                      }, nburns, num_points, pts);
}

static Matrix
point_to_column (const Point &p)
{
  Matrix M (p.dimension (), 1);
  for (unsigned int i = 0; i < p.dimension (); ++i)
    M(i) = p[i];
  return M;
}

// Returns the points, then the starting point, the step scale L ([] for the
// walks without one) and the Gaussian mode ([] for the other densities).
static octave_value_list
do_sample (const octave_value_list &args)
{
  // --- unpack arguments ---
  // args(0): method, args(1): A, args(2): b, args(3): n, args(4): walk,
  // args(5): walk_len, args(6): nburns, args(7): starting point ([] for the
  // Chebyshev center), args(8): L ([] for the default), args(9): seed,
  // args(10): density, args(11): variance, args(12): mode ([] for the
  // Chebyshev center), args(13): bias.  HPolytope.m has validated them all,
  // checked that the walk supports the density, and always gives a seed.
  Matrix A_oct = args(1).matrix_value ();
  Matrix b_oct = args(2).matrix_value ();
  unsigned int num_points = args(3).uint_value ();
  string walk = args(4).string_value ();
  unsigned int walk_len = args(5).uint_value ();
  unsigned int nburns = args(6).uint_value ();
  Matrix start_oct = args(7).matrix_value ();
  bool have_L = ! args(8).isempty ();
  double L = have_L ? args(8).double_value () : 0.0;
  double seed = args(9).double_value ();
  string density = args(10).string_value ();
  double variance = args(11).double_value ();
  Matrix mode_oct = args(12).matrix_value ();
  Matrix bias_oct = args(13).matrix_value ();

  // --- construct HPolytope ---
  Eigen::MatrixXd Ae = oct_to_eigen_matrix (A_oct);
  Eigen::VectorXd be = oct_to_eigen_vector (b_oct);
  unsigned int d = static_cast<unsigned int> (Ae.cols ());
  HPoly P (d, Ae, be);

  // --- Chebyshev ball and starting point ---
  // The ball is computed also when a starting point is given, as in the R
  // package: the default step scales derive from its radius.
  compute_inner_ball (P, "HPolytope.sample");
  Point center = P.InnerBall ().first;
  Point start = center;
  if (start_oct.numel () > 0)
    {
      start = eigen_to_point (oct_to_eigen_vector (start_oct));
      if (! P.is_strictly_in (start))
        error ("HPolytope.sample: STARTING_POINT must lie strictly "
               "inside the polytope.");
    }

  bool gaussian = (density == "gaussian");
  double a = 1.0 / (2.0 * variance);
  Point mode (d);
  if (gaussian)
    mode = (mode_oct.numel () > 0)
           ? eigen_to_point (oct_to_eigen_vector (mode_oct)) : center;

  // --- step scale ---
  // The walk always gets L explicitly, so that the value used can be
  // returned.  Without the user's L it is volesti's own default, computed by
  // the same expressions the walks use: their constructors with parameters
  // differ from the default ones only in taking L.
  bool has_L = (walk != "cdhr" && walk != "rdhr");
  if (has_L && ! have_L)
    {
      if (walk == "ball_walk")
        L = gaussian ? GaussianBallWalk::Walk<HPoly, RNG>::compute_delta (P, a)
                     : BallWalk::Walk<HPoly, RNG>::compute_delta (P);
      else if (walk == "billiard" || walk == "exact_hmc")
        L = compute_diameter<HPoly>::compute<double> (P);
      else  // dikin, vaidya, john: the radius of the Chebyshev ball
        L = P.InnerBall ().second;
    }

  // --- random number generator ---
  RNG rng (d);
  rng.set_seed (static_cast<unsigned> (seed));

  // --- sample ---
  list<Point> pts;
  Point p = start;
  if (density == "uniform")
    {
      if (walk == "cdhr")
        sample_uniform<CDHRWalk> (P, p, rng, walk_len, nburns, num_points,
                                  pts);
      else if (walk == "rdhr")
        sample_uniform<RDHRWalk> (P, p, rng, walk_len, nburns, num_points,
                                  pts);
      else if (walk == "ball_walk")
        sample_uniform<BallWalk> (P, p, rng, walk_len, nburns, num_points,
                                  pts, BallWalk::parameters (L, true));
      else if (walk == "billiard")
        sample_uniform<AcceleratedBilliardWalk>
          (P, p, rng, walk_len, nburns, num_points, pts,
           AcceleratedBilliardWalk::parameters (L, true));
      else if (walk == "dikin")
        sample_uniform<DikinWalk> (P, p, rng, walk_len, nburns, num_points,
                                   pts, DikinWalk::parameters (L, true));
      else if (walk == "vaidya")
        sample_uniform<VaidyaWalk> (P, p, rng, walk_len, nburns, num_points,
                                    pts, VaidyaWalk::parameters (L, true));
      else if (walk == "john")
        sample_uniform<JohnWalk> (P, p, rng, walk_len, nburns, num_points,
                                  pts, JohnWalk::parameters (L, true));
      else
        error ("HPolytope.sample: unknown random walk '%s'.", walk.c_str ());
    }
  else if (gaussian)
    {
      // volesti's Gaussian walks have the mode at the origin: shift P and
      // the starting point by the mode, then shift the points back (as the
      // R package does)
      P.shift (mode.getCoefficients ());
      p = start - mode;
      if (walk == "cdhr")
        sample_gaussian<GaussianCDHRWalk> (P, p, rng, a, walk_len, nburns,
                                           num_points, pts);
      else if (walk == "rdhr")
        sample_gaussian<GaussianRDHRWalk> (P, p, rng, a, walk_len, nburns,
                                           num_points, pts);
      else if (walk == "ball_walk")
        sample_gaussian<GaussianBallWalk>
          (P, p, rng, a, walk_len, nburns, num_points, pts,
           GaussianBallWalk::parameters (L, true));
      else if (walk == "exact_hmc")
        sample_gaussian<GaussianHamiltonianMonteCarloExactWalk>
          (P, p, rng, a, walk_len, nburns, num_points, pts,
           GaussianHamiltonianMonteCarloExactWalk::parameters (L, true, 0,
                                                               false));
      else
        error ("HPolytope.sample: the '%s' walk does not support the "
               "gaussian distribution.", walk.c_str ());
      for (auto &q : pts)
        q += mode;
    }
  else if (density == "exponential")
    {
      // exp (-bias' x): volesti's temperature T is 1
      Point c = eigen_to_point (oct_to_eigen_vector (bias_oct));
      if (walk != "exact_hmc")
        error ("HPolytope.sample: the '%s' walk does not support the "
               "exponential distribution.", walk.c_str ());
      sample_exponential<ExponentialHamiltonianMonteCarloExactWalk>
        (P, p, rng, c, 1.0, walk_len, nburns, num_points, pts,
         ExponentialHamiltonianMonteCarloExactWalk::parameters (L, true, 0,
                                                                false));
    }
  else
    error ("HPolytope.sample: unknown distribution '%s'.", density.c_str ());

  // --- return ---
  octave_value_list ret;
  ret(0) = octave_value (point_list_to_matrix (pts));
  ret(1) = octave_value (point_to_column (start));
  ret(2) = has_L ? octave_value (L) : octave_value (Matrix ());
  ret(3) = gaussian ? octave_value (point_to_column (mode))
                    : octave_value (Matrix ());
  return ret;
}

// Cooling balls (CB).  Returns (log volume, volume); the window length of the
// convergence test follows Rvolesti: 300 for the billiard walk, 3d^2 + 400
// for the others.
static pair<double, double>
volume_cb (HPoly &P, RNG &rng, const string &walk, double error_tol,
           unsigned int walk_len, unsigned int d)
{
  unsigned int win_len = 3 * d * d + 400;
  if (walk == "cdhr")
    return volume_cooling_balls<CDHRWalk> (P, rng, error_tol, walk_len,
                                           win_len);
  else if (walk == "rdhr")
    return volume_cooling_balls<RDHRWalk> (P, rng, error_tol, walk_len,
                                           win_len);
  else if (walk == "ball_walk")
    return volume_cooling_balls<BallWalk> (P, rng, error_tol, walk_len,
                                           win_len);
  else if (walk == "billiard")
    return volume_cooling_balls<AcceleratedBilliardWalk> (P, rng, error_tol,
                                                          walk_len, 300);
  error ("HPolytope.volume: unknown random walk '%s'.", walk.c_str ());
}

// Cooling Gaussians (CG).  There is no Gaussian billiard walk.
static double
volume_cg (HPoly &P, RNG &rng, const string &walk, double error_tol,
           unsigned int walk_len)
{
  if (walk == "cdhr")
    return volume_cooling_gaussians<GaussianCDHRWalk> (P, rng, error_tol,
                                                       walk_len);
  else if (walk == "rdhr")
    return volume_cooling_gaussians<GaussianRDHRWalk> (P, rng, error_tol,
                                                       walk_len);
  else if (walk == "ball_walk")
    return volume_cooling_gaussians<GaussianBallWalk> (P, rng, error_tol,
                                                       walk_len);
  error ("HPolytope.volume: the CG algorithm does not support the '%s' "
         "random walk.", walk.c_str ());
}

// Sequence of balls (SoB).
static double
volume_sob (HPoly &P, RNG &rng, const string &walk, double error_tol,
            unsigned int walk_len)
{
  if (walk == "cdhr")
    return volume_sequence_of_balls<CDHRWalk> (P, rng, error_tol, walk_len,
                                               1);
  else if (walk == "rdhr")
    return volume_sequence_of_balls<RDHRWalk> (P, rng, error_tol, walk_len,
                                               1);
  else if (walk == "ball_walk")
    return volume_sequence_of_balls<BallWalk> (P, rng, error_tol, walk_len,
                                               1);
  else if (walk == "billiard")
    return volume_sequence_of_balls<AcceleratedBilliardWalk> (P, rng,
                                                              error_tol,
                                                              walk_len, 1);
  error ("HPolytope.volume: unknown random walk '%s'.", walk.c_str ());
}

static octave_value_list
do_volume (const octave_value_list &args)
{
  // --- unpack arguments ---
  // args(0): method, args(1): A, args(2): b, args(3): algorithm,
  // args(4): random walk, args(5): walk_len, args(6): error, args(7): seed.
  // HPolytope.m has filled in the defaults and validated the names.
  Matrix A_oct = args(1).matrix_value ();
  Matrix b_oct = args(2).matrix_value ();
  string algorithm = args(3).string_value ();
  string walk = args(4).string_value ();
  unsigned int walk_len = args(5).uint_value ();
  double error_tol = args(6).double_value ();
  double seed = args(7).double_value ();

  // --- construct HPolytope ---
  Eigen::MatrixXd Ae = oct_to_eigen_matrix (A_oct);
  Eigen::VectorXd be = oct_to_eigen_vector (b_oct);
  unsigned int d = static_cast<unsigned int> (Ae.cols ());
  HPoly P (d, Ae, be);

  // --- inner ball ---
  compute_inner_ball (P, "HPolytope.volume");

  // --- random number generator ---
  RNG rng (d);
  if (seed >= 0)
    rng.set_seed (static_cast<unsigned> (seed));

  // --- compute volume ---
  // CB works in log space; the others return the volume itself
  double vol, logvol;
  if (algorithm == "CB")
    {
      pair<double, double> res = volume_cb (P, rng, walk, error_tol,
                                            walk_len, d);
      logvol = res.first;
      vol = res.second;
    }
  else
    {
      if (algorithm == "CG")
        vol = volume_cg (P, rng, walk, error_tol, walk_len);
      else if (algorithm == "SoB")
        vol = volume_sob (P, rng, walk, error_tol, walk_len);
      else
        error ("HPolytope.volume: unknown algorithm '%s'.",
               algorithm.c_str ());
      logvol = std::log (vol);
    }
  // CB reports a failed cooling schedule as volume 0
  if (! (vol > 0) || std::isnan (vol) || std::isnan (logvol))
    error ("HPolytope.volume: volume estimation failed.");

  // --- return ---
  octave_value_list ret;
  ret(0) = octave_value (vol);
  ret(1) = octave_value (logvol);
  return ret;
}


// ---------------------------------------------------------------------------
//  Main entry point
// ---------------------------------------------------------------------------

DEFUN_DLD (__volesti_HPolytope__, args, nargout,
           "-*- texinfo -*-\n\
@deftypefn {ovolesti} {} __volesti_HPolytope__ (@var{method}, @var{A}, \
@var{b}, @dots{})\n\
\n\
Internal oct-file binding for the @qcode{HPolytope} class.\n\
Dispatches on @var{method} to call the appropriate volesti C++ function.\n\
\n\
Users should call the class methods @code{HPolytope.sample} and\n\
@code{HPolytope.volume} instead of calling this function directly.\n\
\n\
@seealso{HPolytope}\n\
@end deftypefn")
{
  octave_value_list retval;

  if (args.length () < 2)
    error ("__volesti_HPolytope__: at least METHOD and A, b are required.");

  string method = args(0).string_value ();

  if (method == "sample")
    {
      if (args.length () != 14)
        error ("__volesti_HPolytope__: 'sample' requires A, b, N, WALK, "
               "WALK_LEN, NBURNS, STARTING_POINT, L, SEED, DENSITY, "
               "VARIANCE, MODE, BIAS.");
    }
  else if (method == "volume")
    {
      if (args.length () != 8)
        error ("__volesti_HPolytope__: 'volume' requires A, b, ALGORITHM, "
               "RANDOM_WALK, WALK_LEN, ERROR, SEED.");
    }
  else
    error ("__volesti_HPolytope__: unknown method '%s'.", method.c_str ());

  // Translate volesti's C++ exceptions into Octave errors.  Octave's own
  // exceptions (error, Ctrl-C, exit) and bad_alloc pass through: the first
  // derives from std::runtime_error and the others from std::exception, so
  // they must be rethrown before the generic handler.
  try
    {
      if (method == "sample")
        retval = do_sample (args);
      else
        retval = do_volume (args);
    }
  catch (const octave::execution_exception &)
    {
      throw;
    }
  catch (const octave::interrupt_exception &)
    {
      throw;
    }
  catch (const octave::exit_exception &)
    {
      throw;
    }
  catch (const std::bad_alloc &)
    {
      throw;
    }
  catch (const std::exception &e)
    {
      error ("HPolytope.%s: %s.", method.c_str (), e.what ());
    }

  return retval;
}
