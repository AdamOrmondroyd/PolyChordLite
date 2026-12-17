
!> Module containing utilities to generate random numbers

module random_module
    use utils_module, only: dp

#ifdef MPI
    use mpi_module
#endif

    implicit none           

    contains


    ! ===========================================================================================


    !> Initialise the random number generators
    !! 
    !! Takes an optional argument in case you want to set the seed. Otherwise it
    !! just uses the system time. 
    !!
    !! @todo Write seed to log file

    subroutine initialise_random(mpi_communicator,seed_input)
        use iso_fortran_env, only: int64
        implicit none
        !> Optional seed input.
        !! If this isn't included, then the system time is used
        integer, intent(in) :: mpi_communicator
        integer, optional, intent(in) :: seed_input

        integer,allocatable,dimension(:) :: seed ! vector to be passed to random_seed
#ifdef MPI
        integer :: mpierror
#endif

        integer :: myrank

        integer :: size_seed
        integer :: dt(8)
        integer(int64) :: t
        integer :: i



        ! Get the global ranking
#ifdef MPI
        call MPI_COMM_RANK(mpi_communicator, myrank, mpierror)
#else
        myrank = 0
#endif

        call random_seed(size = size_seed)
        allocate(seed(size_seed))

        if (present(seed_input)) then
            ! If the seed argument is present, initialise stream with this
            t = seed_input
        else

            ! Seed from the system time (hopefully one of these will work on your machine)
            call system_clock(t)
            if (t == 0) then
                call date_and_time(values=dt)
                t = &
                    (dt(1) - 1970) * 365 * 24 * 60 * 60 * 1000 &
                    + dt(2) * 31 * 24 * 60 * 60 * 1000 &
                    + dt(3) * 24 * 60 * 60 * 1000 &
                    + dt(5) * 60 * 60 * 1000 &
                    + dt(6) * 60 * 1000 &
                    + dt(7) * 1000 &
                    + dt(8)
            end if

        end if

#ifdef MPI
        ! Broadcast the system time to all nodes
        call MPI_BCAST(t,1,MPI_INTEGER,0,mpi_communicator,mpierror)      

        ! Augment the seed on each node by adding 1 to it
        t = ieor(t, int(myrank, kind(t)))
#endif
        
        ! set up the seeds for the better generator
        do i=1,size_seed
            seed(i) = basic_random(t)
        end do

        ! Seed the better generator
        call random_seed(put=seed)

        contains

        function basic_random(s)
          integer :: basic_random
          integer(int64) :: s
          if (s == 0) then
             s = 104729
          else
             s = mod(s, 4294967296_int64)
          end if
          s = mod(s * 279470273_int64, 4294967291_int64)
          basic_random = int(mod(s, int(huge(0), int64)), kind(0))
        end function basic_random

    end subroutine initialise_random


    ! ===========================================================================================


    !>  Random unit hypercube coordinate
    !!
    !! Generate a randomly directed unit vector in the unit hypercube

    function random_reals(nDims) result(reals)
        implicit none

        !> Size of coordinate vector
        integer,intent(in) :: nDims 

        ! The output nDims coordinate
        real(dp), dimension(nDims) :: reals

        call random_number(reals)


    end function random_reals

    ! ===========================================================================================

    !>  Random array of logicals, produced with probability p
    function random_logicals(nDims,p)
        implicit none

        !> Size of coordinate vector
        integer,intent(in) :: nDims 

        !> probability of true
        real(dp),intent(in) :: p 

        ! The output nDims coordinate
        logical, dimension(nDims) :: random_logicals

        random_logicals = random_reals(nDims)<p


    end function random_logicals

    ! ===========================================================================================


    !>  Single random real number

    function random_real()
        implicit none

        ! The output nDims coordinate
        real(dp) :: random_real
        real(dp) :: random_real_vec(1)

        random_real_vec = random_reals(1)
        random_real = random_real_vec(1)

    end function random_real

    ! ===========================================================================================


    !>  Bernoulli trials, probability p, or odds ratio p:q for
    !!
    !! http://en.wikipedia.org/wiki/Bernoulli_trial
    !! 
    !! http://en.wikipedia.org/wiki/Odds#Gambling_odds_versus_probabilities
    !!
    !! Returns true with probability p
    !! Returns true with probability p/(p+q)

    function bernoulli_trials(nDims,p,q)
        implicit none

        ! The output nDims coordinate
        integer, intent(in) :: nDims
        real(dp),intent(in) :: p
        real(dp),intent(in),optional :: q

        logical, dimension(nDims) :: bernoulli_trials

        if(present(q)) then
            bernoulli_trials = random_reals(nDims) < p/(p+q)
        else
            bernoulli_trials = random_reals(nDims) < p
        end if


    end function bernoulli_trials

    ! ===========================================================================================


    !>  Bernoulli trial (see above)

    function bernoulli_trial(p,q)
        implicit none

        ! The output nDims coordinate
        real(dp),intent(in) :: p
        real(dp),intent(in),optional :: q

        logical :: bernoulli_trial
        logical :: bernoulli_trial_vec(1)

        if(present(q)) then
            bernoulli_trial_vec = bernoulli_trials(1,p,q)
        else
            bernoulli_trial_vec = bernoulli_trials(1,p)
        end if

        bernoulli_trial = bernoulli_trial_vec(1)

    end function bernoulli_trial

    ! ===========================================================================================


    !>  Random integer between 1 and nmax (inclusive)

    function random_integer(nmax)
        implicit none

        !> Maximum integer to generate
        integer,intent(in) :: nmax

        ! The output nDims coordinate
        integer :: random_integer

        random_integer = ceiling(random_real()*nmax)


    end function random_integer

    ! ===========================================================================================

    !>  Random Gaussian vector
    !!
    !! Generate nDims random gausian numbers with mean 0 and variance 1

    function random_gaussian(nDims)
        use utils_module, only: inv_normal_cdf
        implicit none

        !> Size of vector to be generated
        integer,intent(in) :: nDims

        ! The output unit vector
        real(dp), dimension(nDims) :: random_gaussian

        random_gaussian = inv_normal_cdf(random_reals(nDims))

    end function random_gaussian

    ! ===========================================================================================

    function random_power_law(np)
        implicit none

        integer, intent(in) :: np
        real(dp) :: random_power_law
        
        real(dp) :: x

        call random_number(x)
        random_power_law = log(x)/np

    end function random_power_law

    ! ===========================================================================================

    subroutine random_stdgamma_alpha_ge_1(alpha, x)
        implicit none
        real(dp),intent(in) :: alpha
        real(dp),intent(out) :: x
        real(dp) :: y,t,u1,u2
        do
            call random_number(u1)
            y = -log(u1)
            t = (y/exp(y-1))**(alpha-1)
            call random_number(u2)
            if(u2 <= t) then
                x = alpha*y
                exit
            end if
        end do
    end subroutine random_stdgamma_alpha_ge_1

    ! ===========================================================================================

    subroutine random_stdgamma(alpha, x)
        implicit none
        real(dp),intent(in) :: alpha
        real(dp),intent(out) :: x
        real(dp) :: g,u
        if(alpha<=0) then
            stop "alpha<=0"
        else if(alpha<1) then
            call random_stdgamma_alpha_ge_1(alpha+1.0,g)
            call random_number(u)
            x = g*u**(1.0/alpha)
        else
            call random_stdgamma_alpha_ge_1(alpha,x)
        end if
    end subroutine random_stdgamma

    ! ===========================================================================================

    subroutine random_gamma(alpha,beta,x)
        implicit none
        real(dp),intent(in) :: alpha,beta
        real(dp),intent(out) :: x
        call random_stdgamma(alpha,x)
        x = x*beta
    end subroutine random_gamma

    ! ===========================================================================================

    function dirichlet(alpha) result(y)
        implicit none
        real(dp),intent(in),dimension(:) :: alpha

        real(dp),dimension(size(alpha)) :: y
        integer :: i

        do i = 1, size(alpha)
            call random_gamma(alpha(i), 1.d0, y(i))
        end do
        y = y/sum(y)
    end function


    ! ===========================================================================================


    !>  Random direction vector
    !!
    !! Generate a randomly directed unit vector in nDims dimensional space
    !!
    !! This is done by generating nDims gaussian random numbers with mean 0 and
    !! variance 1. These are spherically symetrically distributed, so
    !! normalising this give a random direction.

    function random_direction(nDims)
        implicit none

        !> Size of vector to be generated
        integer,intent(in) :: nDims

        ! The output unit vector
        real(dp), dimension(nDims) :: random_direction
        real(dp) :: random_direction2

        random_direction2=0
        do while(random_direction2<=0)

            ! Generate nDims gaussian random numbers
            random_direction = random_gaussian(nDims)
            ! Calculate the modulus squared
            random_direction2 = dot_product(random_direction,random_direction)
        end do

        ! normalise the vector
        random_direction = random_direction / sqrt(random_direction2)

    end function random_direction

    ! ===========================================================================================


    !>  Random subspace vector
    !!
    !! Generate a randomly directed unit vector in the nDims-1 dimensional subspace defined by rhat
    !!
    !! This is done by generating nDims gaussian random numbers with mean 0 and
    !! variance 1. These are spherically symetrically distributed, so
    !! normalising this give a random direction.

    function random_subdirection(nDims,rhat)
        implicit none

        !> Size of vector to be generated
        integer,intent(in) :: nDims
        real(dp), dimension(nDims),intent(in) :: rhat

        ! The output unit vector
        real(dp), dimension(nDims) :: random_subdirection
        real(dp) :: random_subdirection2

        random_subdirection2=0
        do while (random_subdirection2<=0)

            ! Generate nDims gaussian random numbers
            random_subdirection = random_gaussian(nDims)

            ! Project into the rhat space
            random_subdirection = random_subdirection - rhat * dot_product(rhat,random_subdirection) / dot_product(rhat,rhat)

            ! Find the modulus squared
            random_subdirection2 = dot_product(random_subdirection,random_subdirection)

        end do
        ! normalise the vector
        random_subdirection = random_subdirection / sqrt(random_subdirection2)

    end function random_subdirection


    ! ===========================================================================================


    !>  Random point in unit sphere
    !!
    !! Generate a uniformly distributed point in the unit n-sphere
    !!
    !! This is done by generating a random direction, and then multiplying it by
    !! a radius distributed as \f$ P(r) ~ r^{d-1}\f$. where \f$d\f$ is the
    !! dimension of the input vector

    function random_point_in_sphere(nDims)
        implicit none

        !> Dimension of sphere
        integer,intent(in) :: nDims 

        ! The output vector
        real(dp), dimension(nDims) :: random_point_in_sphere

        ! Temporary variable for storing a random radius
        real(dp) :: rand_rad


        ! generate a random direction
        random_point_in_sphere = random_direction(nDims)

        ! generate a single random number distributed as ~ r^{d-1}
        rand_rad = random_real()**(1d0/nDims)

        ! Create a point in the sphere
        random_point_in_sphere = random_point_in_sphere * rand_rad


    end function random_point_in_sphere

    !> Construct a randomly oriented ndimensional orthogonormal basis by using 
    !! [Gram-Schmidt Orthogonalisation](http://en.wikipedia.org/wiki/Gram%E2%80%93Schmidt_process). 
    !!
    !! Outputs a matrix where the ith basis vector is stored in basis(:,i)
    function random_orthonormal_basis(nDims) result(basis)
        !> Dimensionality of the basis
        integer, intent(in) ::  nDims

        ! Set of vectors, the ith vector is in basis(:,i)
        real(dp), dimension(nDims,nDims) :: basis

        ! Iterators
        integer :: i,j

        do i=1,nDims
            ! Generate a randomly directed vector 
            basis(:,i) = random_direction(nDims)
            ! Othogonalise it with respect to the other vectors using Gram
            ! Schmidt orthogonalisation
            do j= 1,i-1
                basis(:,i) = basis(:,i)- dot_product(basis(:,i),basis(:,j)) * basis(:,j)
            end do
            ! normalise the vector
            basis(:,i) = basis(:,i)/sqrt(dot_product(basis(:,i),basis(:,i)))
        end do

    end function random_orthonormal_basis


    !> Construct a sequence of nhats composed of several random orthonormal bases
    !!
    !! Outputs a matrix where the ith basis vector is stored in basis(:,i)
    function random_orthonormal_bases(nDims,num_nhats) result(nhats)
        !> Dimensionality of the basis
        integer, intent(in) ::  nDims
        integer, intent(in) ::  num_nhats

        ! Set of vectors, the ith vector is in basis(:,i)
        real(dp), dimension(nDims,num_nhats) :: nhats

        real(dp), dimension(nDims,nDims) :: basis

        integer :: lower_index,upper_index

        ! Fill up the first whole sections with nDims
        lower_index = 1
        upper_index = nDims
        do while(upper_index<num_nhats)
            nhats(:,lower_index:upper_index) = random_orthonormal_basis(nDims)
            lower_index = lower_index+nDims
            upper_index = upper_index+nDims
        end do

        basis = random_orthonormal_basis(nDims)

        nhats(:,lower_index:num_nhats) = basis(:,1:1+num_nhats-lower_index)
        



    end function random_orthonormal_bases

    ! ===========================================================================================
    !> Generate a set of k distinct random integers between [1,m]
    !! There are two ways of doing this:
    !! # Generate successive random numbers, rejecting any which have already
    !!   been found
    !! # Generate a shuffled deck of random numbers, and pick the first k of
    !!   them
    !!
    !! Which of these is the more efficient depends on the size difference of
    !! k and m. In general, the first method will require one to draw an
    !! expected number of random numbers evaluating to:
    !! \f[ m\sum\limits_{i=1}^k \frac{1}{m-(i-1)} \approx m \log\left(\frac{m}{m-k}\right) \f]
    !! whereas the second requires m random numbers to be drawn. The cutoff
    !! moment is therefore when
    !! \f[ k \sim \frac{e-1}{e} n \sim 0.63 n \f]
    !!
    !! We thus use the first method if k is less than 0.63n
    function random_distinct_integers(m,k) result(integers)
        implicit none
        real(dp), parameter :: cutoff=0.6321205588285576784d0

        !> The upper bound of integers to be generated
        integer, intent(in) :: m

        !> The number of distinct integers to be generated
        !! If k is not present, then we generate a shuffled deck of integers
        integer,intent(in) :: k

        ! The returning array
        integer, dimension(k) :: integers

        integer :: i
        integer, dimension(m) :: deck 

        if(k<cutoff*m) then
            ! Case 1, generate by rejection

            i=1
            do while (i<=k)
                ! Draw a random integer
                integers(i) = random_integer(m) 

                ! Move to the next index if it's unique
                if(all(integers(i)/=integers(:i-1))) i=i+1
            end do

        else
            ! Case 2, generate by shuffling

            ! Generate a randomly shuffled deck
            deck = [(i,i=1,m)]
            call shuffle_deck(deck)

            ! output the first k of them
            integers = deck

        end if

    end function random_distinct_integers


    !> Shuffle a 'deck' of integers
    !!
    !! This uses a [Fischer-Yates](http://en.wikipedia.org/wiki/Fisher%E2%80%93Yates_shuffle)
    !! shuffle, which is \f$\mathcal{O}(n)\f$

    subroutine shuffle_deck(deck)
        implicit none

        ! The input deck to be shuffled
        integer, intent(inout), dimension(:) :: deck

        ! Temporary variable for swapping
        integer :: temp

        ! Indices
        integer :: i,j

        ! Size of deck
        integer :: n

        n = size(deck)

        do i=n,1,-1
            ! pick a random integer in [1,i]
            j=random_integer(i)

            ! swap elements i and j
            temp    = deck(i) 
            deck(i) = deck(j)
            deck(j) = temp
        end do

    end subroutine shuffle_deck


    !> This function generates a random integer with variable probability
    !!
    !! The probability is defined by the input array, and need not be
    !! normalised.
    !!
    !! E.g: If one reieves an array (/ 50.0, 120.0, 30.0 /), this function will
    !! return:
    !! |---|-----------------|
    !! | 1 | 25% of the time |
    !! | 2 | 60% of the time |
    !! | 3 | 15% of the time |
    !! |---|-----------------|
    !!
    function random_integer_P(probabilities)
        implicit none
        real(dp), dimension(:),intent(in) :: probabilities

        integer :: random_integer_P

        real(dp) :: norm
        real(dp) :: cdf
        real(dp) :: rand


        ! Calculate normalisation constant
        norm = sum(probabilities)

        ! Generate a random real number
        rand = random_real()

        ! Initialise the cumulative probability at 0
        cdf=0d0

        ! iterate through the array, returning when the cdf is bigger than the
        ! random real.
        do random_integer_P=1,size(probabilities)
            cdf = cdf + probabilities(random_integer_P)/norm
            if(rand<cdf) return
        end do


    end function random_integer_P


    !> Generate a random inverse covariance matrix with unit determinant
    !! 
    subroutine random_inverse_covmat(invcovmat,logdetcovmat,sigma,nDims)
        implicit none
        integer,          intent(in)                         :: nDims
        real(dp), intent(out),dimension(nDims,nDims) :: invcovmat
        real(dp), intent(out)                        :: logdetcovmat
        real(dp), intent(in)                         :: sigma

        real(dp), dimension(nDims)       :: eigenvalues
        real(dp), dimension(nDims,nDims) :: eigenvectors
        integer :: j
        real(dp), parameter :: rng=1d-2

        ! Generate a random basis for the eigenvectors
        eigenvectors = random_orthonormal_basis(nDims)
        ! Generate the eigenvalues logarithmically in [rng,1] * sigma
        do j=1,nDims
            eigenvalues(j)  = sigma * rng**((j-1d0)/(nDims-1d0))
        end do
        ! Sort them lowest to highest for consistency
        !call dlasrt('D',nDims,eigenvalues,info)

        ! Create the inverse covariance matrix in the eigenbasis
        invcovmat = 0d0
        do j=1,nDims
            invcovmat(j,j) = 1d0/eigenvalues(j)**2
        end do

        ! Rotate the matrix into the coordinate basis
        invcovmat = matmul(eigenvectors,matmul(invcovmat,transpose(eigenvectors)))

        ! sum up the logs of the eigenvalues to get the log of the determinant
        logdetcovmat = 2 * sum(log(eigenvalues))

    end subroutine random_inverse_covmat


    !> Generate a random draw from a multivariate gaussian distribution
    !!
    function random_multivariate_gaussian(mu, cov, nDims) result(x)
        use utils_module, only: calc_cholesky
        implicit none
        integer, intent(in) :: nDims
        real(dp), intent(in), dimension(nDims) :: mu
        real(dp), intent(in), dimension(nDims, nDims) :: cov
        real(dp), dimension(nDims, nDims) :: L
        real(dp), dimension(nDims) :: x

        L = calc_cholesky(cov)
        x = mu + matmul(L, random_gaussian(size(mu)))

    end function random_multivariate_gaussian

    function digamma ( x )

    !*****************************************************************************80
    !
    !! DIGAMMA calculates DIGAMMA ( X ) = d ( LOG ( GAMMA ( X ) ) ) / dX
    !
    !  Licensing:
    !
    !    This code is distributed under the GNU LGPL license. 
    !
    !  Modified:
    !
    !    20 March 2016
    !
    !  Author:
    !
    !    Original FORTRAN77 version by Jose Bernardo.
    !    FORTRAN90 version by John Burkardt.
    !
    !  Reference:
    !
    !    Jose Bernardo,
    !    Algorithm AS 103:
    !    Psi ( Digamma ) Function,
    !    Applied Statistics,
    !    Volume 25, Number 3, 1976, pages 315-317.
    !
    !  Parameters:
    !
    !    Input, real ( kind = 8 ) X, the argument of the digamma function.
    !    0 < X.
    !
    !    Output, integer IFAULT, error flag.
    !    0, no error.
    !    1, X <= 0.
    !
    !    Output, real ( kind = 8 ) DIGAMMA, the value of the digamma function at X.
    !
      implicit none

      real ( kind = 8 ), parameter :: c = 8.5D+00
      real ( kind = 8 ), parameter :: euler_mascheroni = 0.57721566490153286060D+00
      real ( kind = 8 ) digamma
      ! integer ( kind = 4 ) ifault
      real ( kind = 8 ) r
      real ( kind = 8 ) x
      real ( kind = 8 ) x2
    !
    !  Check the input.
    !
      if ( x <= 0.0D+00 ) then
        digamma = 0.0D+00
        ! ifault = 1
        return
      end if
    !
    !  Initialize.
    !
      ! ifault = 0
    !
    !  Approximation for small argument.
    !
      if ( x <= 0.000001D+00 ) then
        digamma = - euler_mascheroni - 1.0D+00 / x + 1.6449340668482264365D+00 * x
        return
      end if
    !
    !  Reduce to DIGAMA(X + N).
    !
      digamma = 0.0D+00
      x2 = x

      do while ( x2 < c )
        digamma = digamma - 1.0D+00 / x2
        x2 = x2 + 1.0D+00
      end do
    !
    !  Use Stirling's (actually de Moivre's) expansion.
    !
      r = 1.0D+00 / x2

      digamma = digamma + log ( x2 ) - 0.5D+00 * r

      r = r * r

      digamma = digamma &
        - r * ( 1.0D+00 / 12.0D+00 &
        - r * ( 1.0D+00 / 120.0D+00 &
        - r * ( 1.0D+00 / 252.0D+00 &
        - r * ( 1.0D+00 / 240.0D+00 &
        - r * ( 1.0D+00 / 132.0D+00 ) ) ) ) )

      return
    end

    function trigamma ( x )

    !*****************************************************************************80
    !
    !! TRIGAMMA calculates trigamma(x) = d^2 log(gamma(x)) / dx^2
    !
    !  Modified:
    !
    !    19 January 2008
    !
    !  Author:
    !
    !    Original FORTRAN77 version by BE Schneider.
    !    FORTRAN90 version by John Burkardt.
    !
    !  Reference:
    !
    !    BE Schneider,
    !    Algorithm AS 121:
    !    Trigamma Function,
    !    Applied Statistics, 
    !    Volume 27, Number 1, pages 97-99, 1978.
    !
    !  Parameters:
    !
    !    Input, real ( kind = 8 ) X, the argument of the trigamma function.
    !    0 < X.
    !
    !    Output, integer ( kind = 4 ) IFAULT, error flag.
    !    0, no error.
    !    1, X <= 0.
    !
    !    Output, real ( kind = 8 ) TRIGAMMA, the value of the trigamma function.
    !
      implicit none

      real ( kind = 8 ), parameter :: a = 0.0001D+00
      real ( kind = 8 ), parameter :: b = 5.0D+00
      real ( kind = 8 ), parameter :: b2 =  0.1666666667D+00
      real ( kind = 8 ), parameter :: b4 = -0.03333333333D+00
      real ( kind = 8 ), parameter :: b6 =  0.02380952381D+00
      real ( kind = 8 ), parameter :: b8 = -0.03333333333D+00
      ! integer ( kind = 4 ) ifault
      real ( kind = 8 ) trigamma
      real ( kind = 8 ) x
      real ( kind = 8 ) y
      real ( kind = 8 ) z
    !
    !  Check the input.
    !
      if ( x <= 0.0D+00 ) then
        ! ifault = 1
        trigamma = 0.0D+00
        return
      end if

      ! ifault = 0
      z = x
    !
    !  Use small value approximation if X <= A.
    !
      if ( x <= a ) then
        trigamma = 1.0D+00 / x / x
        return
      end if
    !
    !  Increase argument to ( X + I ) >= B.
    !
      trigamma = 0.0D+00

      do while ( z < b )
        trigamma = trigamma + 1.0D+00 / z / z
        z = z + 1.0D+00
      end do
    !
    !  Apply asymptotic formula if argument is B or greater.
    !
      y = 1.0D+00 / z / z

      trigamma = trigamma + 0.5D+00 * &
          y + ( 1.0D+00 &
        + y * ( b2  &
        + y * ( b4  &
        + y * ( b6  &
        + y *   b8 )))) / z

      return
    end

end module random_module
