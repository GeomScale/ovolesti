## Copyright (C) 2026 Vissarion Fisikopoulos
##
## This file is part of the ovolesti package for GNU Octave.
##
## This program is free software; you can redistribute it and/or modify it under
## the terms of the GNU General Public License as published by the Free Software
## Foundation; either version 3 of the License, or (at your option) any later
## version.
##
## This program is distributed in the hope that it will be useful, but WITHOUT
## ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
## FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more
## details.
##
## You should have received a copy of the GNU General Public License along with
## this program; if not, see <http://www.gnu.org/licenses/>.

## -*- texinfo -*-
## @deftp {ovolesti} HPolytope
##
## An H-representation convex polytope defined by a set of linear inequalities
## @math{@var{A} * x <= @var{b}}.
##
## An @qcode{HPolytope} object holds the constraint matrix @var{A} (each row is
## a halfspace normal) and the right-hand side vector @var{b}.  Methods
## @code{sample} and @code{volume} delegate to the volesti C++ library via
## compiled oct-file bindings.
##
## @code{@var{P} = HPolytope (@var{A}, @var{b})} constructs an H-polytope from
## the constraint matrix @var{A} (m × d) and vector @var{b} (m × 1).
##
## Properties:
##
## @deftp {HPolytope} {property} A
## Constraint matrix (m × d).  Each row is the normal of a halfspace.
## @end deftp
##
## @deftp {HPolytope} {property} b
## Right-hand side vector (m × 1).
## @end deftp
##
## @seealso{HPolytope.sample, HPolytope.volume}
## @end deftp
classdef HPolytope

  properties (SetAccess = private)
    A = []
    b = []
  endproperties

  methods

    ## -*- texinfo -*-
    ## @deftypefn {HPolytope} {@var{P} =} HPolytope (@var{A}, @var{b})
    ##
    ## Construct an H-polytope from a set of linear inequalities.
    ##
    ## @code{@var{P} = HPolytope (@var{A}, @var{b})} returns an @qcode{HPolytope}
    ## object representing the intersection of halfspaces
    ## @math{@var{A} * x <= @var{b}}.
    ##
    ## @var{A} must be a numeric matrix (m constraints × d dimension).
    ## @var{b} must be a numeric column vector with m elements.
    ##
    ## @end deftypefn
    function this = HPolytope (A, b)

      ## Input validation
      if (nargin != 2)
        error ("HPolytope: exactly two arguments (A, b) are required.");
      endif
      if (! isnumeric (A) || ! ismatrix (A))
        error ("HPolytope: A must be a numeric matrix.");
      endif
      if (isempty (A) || rows (A) == 0 || columns (A) == 0)
        error ("HPolytope: A must be non-empty.");
      endif
      if (! isnumeric (b) || ! isvector (b) || isempty (b))
        error ("HPolytope: b must be a non-empty numeric vector.");
      endif
      if (! isreal (A))
        error ("HPolytope: A must be real.");
      endif
      if (! isreal (b))
        error ("HPolytope: b must be real.");
      endif

      ## Coerce b to column vector
      b = b(:);
      m = size (A, 1);

      if (any (isnan (A(:))) || any (isinf (A(:))))
        error ("HPolytope: A must not contain NaN or Inf.");
      endif
      if (any (isnan (b)) || any (isinf (b)))
        error ("HPolytope: b must not contain NaN or Inf.");
      endif
      if (length (b) != m)
        error ("HPolytope: b must have the same number of rows as A.");
      endif

      this.A = A;
      this.b = b;

    endfunction

    ## -*- texinfo -*-
    ## @deftypefn  {HPolytope} {@var{pts} =} sample (@var{P}, @var{n})
    ## @deftypefnx {HPolytope} {@var{pts} =} sample (@var{P}, @var{n}, @
    ##                                    @var{Name}, @var{Value}, @dots{})
    ## @deftypefnx {HPolytope} {@var{pts} =} sample (@var{P}, @var{n}, @
    ##                                    @var{density}, @var{Name}, @var{Value}, @
    ##                                    @dots{})
    ## @deftypefnx {HPolytope} {[@var{pts}, @var{info}] =} sample (@dots{})
    ##
    ## Draw random points from the polytope.
    ##
    ## @code{@var{pts} = sample (@var{P}, @var{n})} draws @var{n} points from
    ## the uniform distribution on @var{P} with the billiard walk.  @var{pts}
    ## is a d × @var{n} matrix with one point per column.  @var{n} must be an
    ## integer between 1 and @math{2^32 - 1}.
    ##
    ## The points are successive states of a random walk (a Markov chain)
    ## started at an interior point, so they follow the target distribution
    ## only approximately and are correlated.  Larger @qcode{'walk_length'}
    ## and @qcode{'nburns'} reduce both effects at a proportional cost.
    ##
    ## @var{density} selects the target distribution.  It is either the name
    ## of a distribution, which then takes the default parameters, or a
    ## scalar struct whose field @qcode{density} names the distribution and
    ## whose other fields set the parameters; an omitted field takes its
    ## default.  Field names are case insensitive.  Fields that do not belong
    ## to the distribution are an error.
    ##
    ## @table @asis
    ## @item @qcode{'uniform'}
    ## The uniform distribution on @var{P} (the default when @var{density} is
    ## omitted).  It has no parameters.
    ##
    ## @item @qcode{'gaussian'}
    ## The spherical Gaussian restricted to @var{P}, with density proportional
    ## to @math{exp (-||x - mode||^2 / (2 * variance))}.  Field
    ## @qcode{variance} is a positive scalar (default 1) and field
    ## @qcode{mode} a real vector with d elements (default: the Chebyshev
    ## center of @var{P}).  The mode may lie outside @var{P}.
    ##
    ## @item @qcode{'exponential'}
    ## The exponential distribution restricted to @var{P}, with density
    ## proportional to @math{exp (-bias' * x)}.  Field @qcode{bias} is a real
    ## vector with d elements (default: the first unit vector).  The R package
    ## also takes a @qcode{variance} and uses @math{bias / variance}; here,
    ## pass that quotient as @qcode{bias}.
    ## @end table
    ##
    ## For example, @code{struct ('density', 'gaussian', 'variance', 2)}.
    ##
    ## The random walk is set by @var{Name}, @var{Value} pairs (names are case
    ## insensitive).  If a name is given more than once, the last value is
    ## used and a warning is issued:
    ##
    ## @table @asis
    ## @item @qcode{'walk'}
    ## The random walk, from the table below.  The default is
    ## @qcode{'billiard'} for the uniform distribution, @qcode{'cdhr'} for the
    ## Gaussian and @qcode{'exact_hmc'} for the exponential.
    ##
    ## @item @qcode{'walk_length'}
    ## The number of steps of the walk between two returned points, an
    ## integer between 1 and @math{2^32 - 1} (default 1).
    ##
    ## @item @qcode{'nburns'}
    ## The number of points generated and discarded before the first returned
    ## one, an integer between 0 and @math{2^32 - 1} (default 0).
    ##
    ## @item @qcode{'starting_point'}
    ## A real vector with d elements, strictly inside @var{P}, where the walk
    ## starts.  The default is the Chebyshev center of @var{P} (the center of
    ## its largest inscribed ball).
    ##
    ## @item @qcode{'L'}
    ## A positive scalar that sets the scale of the walk's steps; its meaning
    ## depends on the walk (see the table).  Walks without such a parameter
    ## reject it.  By default volesti derives it from @var{P}.
    ## @qcode{'BaW_rad'} is accepted as another name for it with the ball
    ## walk, as in the R package.
    ##
    ## @item @qcode{'seed'}
    ## An integer between 0 and @math{2^32 - 1} that seeds the random number
    ## generator, so that repeated calls return the same points.  If omitted
    ## or empty, a seed is taken from the clock; @var{info} reports it.
    ## @end table
    ##
    ## The random walks, with the distributions each one supports and the
    ## meaning and default of @qcode{'L'} (r is the radius of the Chebyshev
    ## ball of @var{P}; for the Gaussian, variance is that of @var{density}):
    ##
    ## @multitable @columnfractions 0.2 0.2 0.6
    ## @headitem @qcode{'walk'} @tab distributions @tab @qcode{'L'} (default)
    ## @item @qcode{'cdhr'}
    ## @tab uniform, Gaussian
    ## @tab none (coordinate-directions hit-and-run)
    ## @item @qcode{'rdhr'}
    ## @tab uniform, Gaussian
    ## @tab none (random-directions hit-and-run)
    ## @item @qcode{'ball_walk'}
    ## @tab uniform, Gaussian
    ## @tab radius of the ball (@math{4r/sqrt(d)}; for the Gaussian,
    ## @math{4r/sqrt(max(1, 1/(2*variance)) * d)})
    ## @item @qcode{'billiard'}
    ## @tab uniform
    ## @tab maximum length of a trajectory (@math{2 sqrt(d) r})
    ## @item @qcode{'dikin'}, @qcode{'vaidya'}, @qcode{'john'}
    ## @tab uniform
    ## @tab radius of the ellipsoid of the step (r)
    ## @item @qcode{'exact_hmc'}
    ## @tab Gaussian, exponential
    ## @tab maximum travel time of a trajectory (@math{2 sqrt(d) r})
    ## @end multitable
    ##
    ## @qcode{'billiard'} is volesti's accelerated billiard walk.
    ##
    ## The R package's walk codes are accepted too: @qcode{'CDHR'},
    ## @qcode{'RDHR'}, @qcode{'BaW'} (ball walk), @qcode{'BiW'} and
    ## @qcode{'aBiW'} (both the billiard walk), @qcode{'dikin'},
    ## @qcode{'vaidya'}, @qcode{'john'} and @qcode{'ExactHMC'}.  The Python package volestipy uses the names of the
    ## table for the walks it offers.
    ##
    ## The optional output @var{info} is a struct that records the settings
    ## the call used, defaults included, so that any call can be repeated:
    ##
    ## @table @asis
    ## @item @qcode{density}
    ## The target distribution, as a @var{density} struct with all its
    ## parameters (the Gaussian's default mode is the Chebyshev center
    ## volesti computed).
    ## @item @qcode{walk}, @qcode{walk_length}, @qcode{nburns}
    ## The random walk and its settings.
    ## @item @qcode{starting_point}
    ## The point where the walk started.
    ## @item @qcode{L}
    ## The step scale the walk used (empty for @qcode{'cdhr'} and
    ## @qcode{'rdhr'}).
    ## @item @qcode{seed}
    ## The seed of the random number generator, also when it was taken from
    ## the clock.
    ## @end table
    ##
    ## @var{P} must be bounded and have a nonempty interior; otherwise an error
    ## is raised.
    ##
    ## Examples:
    ##
    ## @example
    ## @group
    ## P = HPolytope ([eye(2); -eye(2)], ones (4, 1));
    ## pts = sample (P, 1000);
    ## pts = sample (P, 1000, 'walk', 'cdhr', 'walk_length', 5, 'seed', 42);
    ## g = struct ('density', 'gaussian', 'variance', 0.5);
    ## pts = sample (P, 1000, g, 'nburns', 100);
    ## pts = sample (P, 1000, 'gaussian', 'walk', 'rdhr');
    ## [pts, info] = sample (P, 1000);
    ## again = sample (P, 1000, 'seed', info.seed);    # the same points
    ## @end group
    ## @end example
    ##
    ## @seealso{HPolytope.volume}
    ## @end deftypefn
    function [pts, info] = sample (this, n, varargin)

      ## Input validation
      if (nargin < 2)
        error ("HPolytope.sample: N is required.");
      endif
      if (numel (varargin) > 0 && isnumeric (varargin{1}))
        error (strcat ("HPolytope.sample: the form sample (P, WALK_LEN,", ...
                       " NUM_POINTS, ...) was removed in ovolesti 0.0.2;", ...
                       " use sample (P, N, 'walk_length', WALK_LEN)."));
      endif
      if (! isCount (n))
        error (strcat ("HPolytope.sample: N must be an integer", ...
                       " between 1 and 2^32 - 1."));
      endif
      d = columns (this.A);

      ## Target distribution: a struct, or a distribution name alone
      densities = {'uniform', 'gaussian', 'exponential'};
      if (numel (varargin) > 0 && (isstruct (varargin{1}) ...
                                   || ! isempty (matchName (varargin{1}, ...
                                                            densities))))
        [density, variance, gaussMode, bias] = checkDensity (varargin{1}, d);
        varargin(1) = [];
        hasDensity = true;
      else
        density = 'uniform';
        hasDensity = false;
        variance = 1;
        gaussMode = [];
        bias = [];
      endif

      ## Random-walk options
      optNames = {'walk', 'walk_length', 'nburns', 'starting_point', ...
                  'L', 'BaW_rad', 'seed'};
      dfValues = {[], 1, 0, [], [], [], []};
      varargin = keepLastOption (varargin, optNames, "HPolytope.sample");
      [walk, walk_len, nburns, starting_point, L, bawRad, seed, args] = ...
                        parsePairedArguments (optNames, dfValues, varargin);
      if (! isempty (args))
        if (ischar (args{1}) && isrow (args{1}))
          if (any (strcmpi (args{1}, optNames)))
            error ("HPolytope.sample: option '%s' has no value.", args{1});
          endif
          if (! isempty (matchName (args{1}, densities)))
            error (strcat ("HPolytope.sample: the distribution '%s' must", ...
                           " come right after N."), args{1});
          elseif (! hasDensity && strcmp (args{1}, varargin{1}))
            error (strcat ("HPolytope.sample: '%s' is neither a", ...
                           " distribution ('uniform', 'gaussian',", ...
                           " 'exponential') nor an option."), args{1});
          endif
          error ("HPolytope.sample: unknown option '%s'.", args{1});
        endif
        error (strcat ("HPolytope.sample: options must be Name, Value", ...
                       " pairs, after an optional DENSITY."));
      endif

      ## Walk, by the distributions it supports
      switch (density)
        case 'uniform'
          walks = {'cdhr', 'rdhr', 'ball_walk', 'billiard', 'dikin', ...
                   'vaidya', 'john'};
          dfWalk = 'billiard';
        case 'gaussian'
          walks = {'cdhr', 'rdhr', 'ball_walk', 'exact_hmc'};
          dfWalk = 'cdhr';
        case 'exponential'
          walks = {'exact_hmc'};
          dfWalk = 'exact_hmc';
      endswitch
      if (isempty (walk))
        walk = dfWalk;
      else
        allWalks = {'cdhr', 'rdhr', 'ball_walk', 'billiard', 'dikin', ...
                    'vaidya', 'john', 'exact_hmc'};
        name = matchWalk (walk, allWalks);
        if (isempty (name))
          error (strcat ("HPolytope.sample: WALK must be 'cdhr', 'rdhr',", ...
                         " 'ball_walk', 'billiard', 'dikin', 'vaidya',", ...
                         " 'john' or 'exact_hmc'."));
        elseif (! any (strcmp (name, walks)))
          error (strcat ("HPolytope.sample: the '%s' walk does not", ...
                         " support the %s distribution."), name, density);
        endif
        walk = name;
      endif

      if (! isCount (walk_len))
        error (strcat ("HPolytope.sample: WALK_LENGTH must be an integer", ...
                       " between 1 and 2^32 - 1."));
      endif
      if (! (isCount (nburns) || (isnumeric (nburns) && isscalar (nburns) ...
                                  && nburns == 0)))
        error (strcat ("HPolytope.sample: NBURNS must be an integer", ...
                       " between 0 and 2^32 - 1."));
      endif

      ## Step scale: 'L', or 'BaW_rad' for the ball walk
      if (! isempty (bawRad))
        if (! isempty (L))
          error ("HPolytope.sample: give only one of 'L' and 'BaW_rad'.");
        elseif (! strcmp (walk, 'ball_walk'))
          error ("HPolytope.sample: 'BaW_rad' applies only to the ball walk.");
        endif
        L = bawRad;
      endif
      if (! isempty (L))
        if (! any (strcmp (walk, {'ball_walk', 'billiard', 'dikin', ...
                                  'vaidya', 'john', 'exact_hmc'})))
          error ("HPolytope.sample: the '%s' walk takes no 'L'.", walk);
        endif
        if (! isPositive (L))
          error ("HPolytope.sample: L must be a positive finite scalar.");
        endif
        L = double (L);
      endif

      if (! isempty (starting_point))
        starting_point = checkVector (starting_point, d, ...
                                      "HPolytope.sample", "STARTING_POINT");
      endif
      seed = checkSeed (seed, "HPolytope.sample");
      if (seed < 0)
        ## Seed from the clock here, not in volesti, so that INFO can report it
        seed = clockSeed ();
      endif
      checkPolytope (this.A, this.b, "HPolytope.sample");

      ## The oct-file returns the points, then the starting point, the initial
      ## step scale (empty for cdhr and rdhr) and the Gaussian mode it used.
      if (nargout < 2)
        pts = __volesti_HPolytope__ ("sample", this.A, this.b, n, walk, ...
                                     walk_len, nburns, starting_point, L, ...
                                     seed, density, variance, gaussMode, bias);
      else
        [pts, start, L, gaussMode] = ...
          __volesti_HPolytope__ ("sample", this.A, this.b, n, walk, ...
                                 walk_len, nburns, starting_point, L, ...
                                 seed, density, variance, gaussMode, bias);
        switch (density)
          case 'uniform'
            dens = struct ('density', density);
          case 'gaussian'
            dens = struct ('density', density, 'variance', variance, ...
                           'mode', gaussMode);
          case 'exponential'
            dens = struct ('density', density, 'bias', bias);
        endswitch
        info = struct ('density', dens, 'walk', walk, ...
                       'walk_length', double (walk_len), ...
                       'nburns', double (nburns), 'starting_point', start, ...
                       'L', L, 'seed', seed);
      endif

    endfunction

    ## -*- texinfo -*-
    ## @deftypefn  {HPolytope} {@var{vol} =} volume (@var{P})
    ## @deftypefnx {HPolytope} {@var{vol} =} volume (@var{P}, @var{algorithm})
    ## @deftypefnx {HPolytope} {@var{vol} =} volume (@var{P}, @var{algorithm}, @
    ##                                    @var{walk_len})
    ## @deftypefnx {HPolytope} {@var{vol} =} volume (@var{P}, @var{algorithm}, @
    ##                                    @var{walk_len}, @var{error})
    ## @deftypefnx {HPolytope} {@var{vol} =} volume (@var{P}, @var{algorithm}, @
    ##                                    @var{walk_len}, @var{error}, @var{seed})
    ## @deftypefnx {HPolytope} {@var{vol} =} volume (@var{P}, @var{algorithm}, @
    ##                                    @var{walk_len}, @var{error}, @var{seed}, @
    ##                                    @var{random_walk})
    ## @deftypefnx {HPolytope} {[@var{vol}, @var{logvol}] =} volume (@dots{})
    ##
    ## Estimate the volume of the polytope.
    ##
    ## @code{@var{vol} = volume (@var{P})} returns an estimate of the volume of
    ## @var{P} computed by the cooling-balls algorithm with default parameters.
    ##
    ## @var{algorithm} selects the volume algorithm:
    ##
    ## @table @asis
    ## @item @qcode{'CB'}
    ## Cooling balls (default).
    ## @item @qcode{'CG'}
    ## Cooling Gaussians.
    ## @item @qcode{'SoB'}
    ## Sequence of balls.
    ## @end table
    ##
    ## @var{walk_len} is the number of random-walk steps between two points.
    ## It must be an integer between 1 and @math{2^32 - 1}.
    ##
    ## @var{error} is the target relative error, a positive finite scalar.
    ##
    ## @var{seed} is an integer between 0 and @math{2^32 - 1} that seeds the
    ## random number generator, so that repeated calls return the same
    ## estimate.  If omitted or empty, the generator is seeded from the clock.
    ##
    ## @var{random_walk} selects the random walk:
    ##
    ## @table @asis
    ## @item @qcode{'cdhr'}
    ## Coordinate-directions hit-and-run.
    ## @item @qcode{'rdhr'}
    ## Random-directions hit-and-run.
    ## @item @qcode{'ball_walk'}
    ## Ball walk.
    ## @item @qcode{'billiard'}
    ## Billiard walk (volesti's accelerated billiard walk).  It is not
    ## available with @qcode{'CG'}.
    ## @end table
    ##
    ## The R package's codes @qcode{'CDHR'}, @qcode{'RDHR'}, @qcode{'BaW'},
    ## @qcode{'BiW'} and @qcode{'aBiW'} are accepted too.
    ##
    ## Names are case insensitive.  An omitted or empty argument takes its
    ## default, which depends on @var{algorithm} (d is the dimension):
    ##
    ## @multitable @columnfractions 0.2 0.25 0.25 0.3
    ## @headitem @var{algorithm} @tab @var{random_walk} @tab @var{walk_len}
    ## @tab @var{error}
    ## @item @qcode{'CB'} @tab @qcode{'billiard'} @tab 1 @tab 0.1
    ## @item @qcode{'CG'} @tab @qcode{'cdhr'} @tab 1 @tab 0.1
    ## @item @qcode{'SoB'} @tab @qcode{'cdhr'} @tab @math{10 + d/10}, rounded
    ## down @tab 1
    ## @end multitable
    ##
    ## @var{logvol} is the natural logarithm of the volume.  The cooling-balls
    ## algorithm computes it directly, so it stays finite in high dimension
    ## even when @var{vol} overflows to @code{Inf}.
    ##
    ## @var{P} must be bounded and have a nonempty interior; otherwise an error
    ## is raised.
    ##
    ## @seealso{HPolytope.sample}
    ## @end deftypefn
    function [vol, logvol] = volume (this, algorithm, walk_len, error_tol, ...
                                     seed, random_walk)

      ## Input validation
      if (nargin < 2 || isempty (algorithm))
        algorithm = 'CB';
      endif
      algorithm = matchName (algorithm, {'CB', 'CG', 'SoB'});
      if (isempty (algorithm))
        error ("HPolytope.volume: ALGORITHM must be 'CB', 'CG' or 'SoB'.");
      endif
      if (nargin < 3 || isempty (walk_len))
        if (strcmp (algorithm, 'SoB'))
          walk_len = floor (10 + columns (this.A) / 10);
        else
          walk_len = 1;
        endif
      endif
      if (nargin < 4 || isempty (error_tol))
        if (strcmp (algorithm, 'SoB'))
          error_tol = 1;
        else
          error_tol = 0.1;
        endif
      endif
      if (nargin < 5)
        seed = [];
      endif
      if (nargin < 6 || isempty (random_walk))
        if (strcmp (algorithm, 'CB'))
          random_walk = 'billiard';
        else
          random_walk = 'cdhr';
        endif
      endif
      if (! isCount (walk_len))
        error (strcat ("HPolytope.volume: WALK_LEN must be an integer", ...
                       " between 1 and 2^32 - 1."));
      endif
      if (! isnumeric (error_tol) || ! isreal (error_tol) ...
          || ! isscalar (error_tol) || ! isfinite (error_tol) || error_tol <= 0)
        error ("HPolytope.volume: ERROR must be a positive finite scalar.");
      endif
      seed = checkSeed (seed, "HPolytope.volume");
      random_walk = matchWalk (random_walk, {'cdhr', 'rdhr', 'ball_walk', ...
                                             'billiard'});
      if (isempty (random_walk))
        error (strcat ("HPolytope.volume: RANDOM_WALK must be 'cdhr',", ...
                       " 'rdhr', 'ball_walk' or 'billiard'."));
      endif
      if (strcmp (algorithm, 'CG') && strcmp (random_walk, 'billiard'))
        error (strcat ("HPolytope.volume: the CG algorithm does not", ...
                       " support the billiard walk."));
      endif
      checkPolytope (this.A, this.b, "HPolytope.volume");

      [vol, logvol] = __volesti_HPolytope__ ("volume", this.A, this.b, ...
                                             algorithm, random_walk, ...
                                             walk_len, error_tol, seed);

    endfunction

  endmethods

endclassdef

## Return the element of CHOICES that equals NAME ignoring case, or '' if NAME
## is not a character vector or matches none of them.
function name = matchName (name, choices)
  if (ischar (name) && isrow (name))
    idx = find (strcmpi (name, choices), 1);
  else
    idx = [];
  endif
  if (isempty (idx))
    name = '';
  else
    name = choices{idx};
  endif
endfunction

## Resolve a walk name: R's codes map to ovolesti's names, then NAME is matched
## against CHOICES ignoring case.  Returns '' if nothing matches.
function name = matchWalk (name, choices)
  aliases = {'BaW', 'ball_walk'; 'BiW', 'billiard'; 'aBiW', 'billiard'; ...
             'ExactHMC', 'exact_hmc'};
  if (ischar (name) && isrow (name))
    idx = find (strcmpi (name, aliases(:,1)), 1);
    if (! isempty (idx))
      name = aliases{idx,2};
    endif
  endif
  name = matchName (name, choices);
endfunction

## True if X is a real integer scalar that fits in a C++ unsigned int and is
## at least 1 (used for counts such as N and WALK_LEN).
function tf = isCount (x)
  tf = isnumeric (x) && isreal (x) && isscalar (x) ...
       && x >= 1 && x <= double (intmax ('uint32')) && x == fix (x);
endfunction

## True if X is a real, positive, finite scalar.
function tf = isPositive (x)
  tf = isnumeric (x) && isreal (x) && isscalar (x) && isfinite (x) && x > 0;
endfunction

## Check that X is a real finite vector with D elements and return it as a
## double column.  NAME is the argument's name in error messages.
function x = checkVector (x, d, scope, name)
  if (! isnumeric (x) || ! isreal (x) || ! isvector (x) || numel (x) != d)
    error ("%s: %s must be a real vector with %d elements.", scope, name, d);
  endif
  x = double (x(:));
  if (! all (isfinite (x)))
    error ("%s: %s must not contain NaN or Inf.", scope, name);
  endif
endfunction

## Of the Name, Value pairs in ARGS whose name is one of NAMES (ignoring
## case), keep only the last pair for each name, with a warning.  Pairs that
## are incomplete or have no such name are left for the parser to reject.
function args = keepLastOption (args, names, scope)
  drop = false (size (args));
  seen = {};
  for k = (numel (args) - 1 - mod (numel (args), 2)):-2:1
    name = matchName (args{k}, names);
    if (isempty (name))
      continue;
    endif
    if (any (strcmp (name, seen)))
      drop([k, k + 1]) = true;
    else
      seen{end + 1} = name;
    endif
  endfor
  warned = {};
  for k = find (drop(1:2:end)) * 2 - 1
    name = matchName (args{k}, names);
    if (! any (strcmp (name, warned)))
      warning ("ovolesti:repeated-option", ...
               "%s: option '%s' given more than once; using the last value.",
               scope, name);
      warned{end + 1} = name;
    endif
  endfor
  args(drop) = [];
endfunction

## Validate the DENSITY argument of HPolytope.sample (a struct, or a
## distribution name alone) and fill in the defaults of its parameters.
## Field names are matched ignoring case.  GAUSSMODE is [] for the Chebyshev
## center.
function [density, variance, gaussMode, bias] = checkDensity (s, d)
  scope = "HPolytope.sample";
  if (ischar (s))
    s = struct ('density', s);
  endif
  if (! isscalar (s))
    error ("%s: DENSITY must be a scalar struct with a 'density' field.", ...
           scope);
  endif
  ## Lower-case the field names, so that 'Variance' means 'variance'
  names = fieldnames (s);
  lnames = lower (names);
  [~, first] = unique (lnames, 'first');
  if (numel (first) < numel (names))
    k = setdiff (1:numel (names), first)(1);
    j = find (strcmp (lnames{k}, lnames), 1);
    error ("%s: DENSITY fields '%s' and '%s' differ only in case.", ...
           scope, names{j}, names{k});
  endif
  t = struct ();
  for k = 1:numel (names)
    t.(lnames{k}) = s.(names{k});
  endfor
  s = t;
  given = names;               # the user's spelling, for error messages
  if (! isfield (s, 'density'))
    error ("%s: DENSITY must be a scalar struct with a 'density' field.", ...
           scope);
  endif
  density = matchName (s.density, {'uniform', 'gaussian', 'exponential'});
  if (isempty (density))
    error (strcat ("%s: DENSITY.density must be 'uniform', 'gaussian'", ...
                   " or 'exponential'."), scope);
  endif
  switch (density)
    case 'uniform'
      fields = {'density'};
    case 'gaussian'
      fields = {'density', 'variance', 'mode'};
    case 'exponential'
      fields = {'density', 'bias'};
  endswitch
  bad = find (! ismember (lnames, fields), 1);
  if (! isempty (bad))
    if (! any (strcmp (lnames{bad}, {'variance', 'mode', 'bias'})))
      error (strcat ("%s: unknown DENSITY field '%s'; the fields are", ...
                     " 'density', 'variance', 'mode' and 'bias'."), ...
             scope, given{bad});
    elseif (strcmp (density, 'exponential') && strcmp (lnames{bad}, 'variance'))
      error (strcat ("%s: the exponential distribution takes no variance;", ...
                     " pass BIAS / VARIANCE as 'bias'."), scope);
    endif
    error ("%s: field '%s' does not apply to the %s distribution.", ...
           scope, given{bad}, density);
  endif
  variance = 1;
  if (isfield (s, 'variance') && ! isempty (s.variance))
    if (! isPositive (s.variance))
      error ("%s: DENSITY.variance must be a positive finite scalar.", scope);
    endif
    variance = double (s.variance);
  endif
  gaussMode = [];
  if (isfield (s, 'mode') && ! isempty (s.mode))
    gaussMode = checkVector (s.mode, d, scope, "DENSITY.mode");
  endif
  bias = [];
  if (strcmp (density, 'exponential'))
    bias = [1; zeros(d - 1, 1)];
    if (isfield (s, 'bias') && ! isempty (s.bias))
      bias = checkVector (s.bias, d, scope, "DENSITY.bias");
    endif
  endif
endfunction

## A seed for an unseeded call: the clock in microseconds, modulo 2^32.
function seed = clockSeed ()
  seed = mod (floor (time () * 1e6), 2^32);
endfunction

## Validate SEED and map it to the oct-file convention (-1 means unseeded).
function seed = checkSeed (seed, scope)
  if (isempty (seed))
    seed = -1;
  elseif (! isnumeric (seed) || ! isreal (seed) || ! isscalar (seed) ...
          || ! (seed >= 0 && seed <= double (intmax ('uint32'))) ...
          || seed != fix (seed))
    error ("%s: SEED must be an integer between 0 and 2^32 - 1.", scope);
  else
    seed = double (seed);
  endif
endfunction

## Raise an error unless the polytope {x : A*x <= b} is bounded and has a
## nonempty interior.  volesti assumes both, and aborts or returns garbage
## otherwise.  Two small LPs decide this:
##  - the Chebyshev ball, max r s.t. A*x + norm (A(i,:))*r <= b, r >= 0, is
##    infeasible for an empty polytope and has r = 0 for a flat one;
##  - by Stiemke's lemma, A*y <= 0 has no solution with A*y != 0 if and only
##    if A'*l = 0 for some l > 0, so with rank (A) = d the polytope is bounded.
function checkPolytope (A, b, scope)
  A = full (double (A));
  b = full (double (b));
  [m, d] = size (A);
  param = struct ('msglev', 0, 'presol', 0);
  GLP_NOFEAS = 4;
  GLP_OPT = 5;
  GLP_UNBND = 6;
  ## Chebyshev ball
  [~, r, errnum, extra] = glpk ([zeros(d, 1); 1], [A, sqrt(sumsq (A, 2))], ...
                                b, [-Inf(d, 1); 0], [], repmat ('U', 1, m), ...
                                repmat ('C', 1, d + 1), -1, param);
  if (errnum == 0 && extra.status == GLP_NOFEAS)
    error ("%s: the polytope is empty.", scope);
  elseif (errnum == 0 && extra.status == GLP_UNBND)
    error ("%s: the polytope is unbounded.", scope);
  elseif (errnum != 0)
    error ("%s: unable to check the polytope (glpk error %d).", scope, errnum);
  elseif (extra.status != GLP_OPT)
    error ("%s: unable to check the polytope (glpk status %d).", scope, ...
           extra.status);
  endif
  if (r <= 1e-8)
    error ("%s: the polytope has an empty interior.", scope);
  endif
  ## Boundedness
  [~, ~, errnum, extra] = glpk (zeros (m, 1), A', zeros (d, 1), ones (m, 1), ...
                                [], repmat ('S', 1, d), repmat ('C', 1, m), ...
                                1, param);
  if (errnum != 0)
    error ("%s: unable to check the polytope (glpk error %d).", scope, errnum);
  elseif (extra.status != GLP_OPT || rank (A) < d)
    error ("%s: the polytope is unbounded.", scope);
  endif
endfunction
