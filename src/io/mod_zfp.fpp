module mod_zfp

!> Our error criterion is
!>   |Q-q| <= rel_tol*(|q|+rel_eps*M|q|),
!> for data q, compressed data Q, and M a max over a block.
!> A block is made up of smaller 4^3 ZFP blocks which we call 'chunks'. A block
!> is padded by copying the interior edge over, so padding does not affect
!> maxima. We write m for a max over a chunk (in discussion below).
!> We use ZFP in fixed precision mode, which is parameterized by an integer
!> precision paramater p in [1,64].

#:if defined('COMPRESS_ZFP')
  use, intrinsic :: iso_c_binding
  use zfp
  use mod_comm_lib, only: mpistop
  implicit none
  private

  public :: zfp_padded_dim
  public :: zfp_max_field_nbytes
  public :: zfp_compress_field_adaptive_dp
  public :: zfp_compress_field_adaptive_sp

  !> Staging arrays, dynamically reallocated.
  double precision, allocatable, target, save :: pad_dp(:,:,:), dec_dp(:,:,:)
  real(kind=4),     allocatable, target, save :: pad_sp(:,:,:), dec_sp(:,:,:)

  !> Scratch streams of the precision search: the current trial, and the
  !> smallest-precision stream that satisfied the tolerance so far (so that it
  !> does not have to be recomputed).
  integer(kind=1), allocatable, target, save :: trial_buf(:), best_buf(:)
  !> Their size: the worst-case stream of a field of this shape and type.
  integer(kind=8), save :: stream_nbytes = 0
  integer, save         :: stream_shape(3) = 0
  logical, save         :: stream_dp = .false.

  !> Corrected zFORp interfaces. They lack the value attribute, not usable.
  interface
    function zfp_write_header_c(stream, field, mask) result(num_bits)&
        bind(c, name="zfp_write_header")
      import :: c_ptr, c_int, c_size_t
      type(c_ptr), value    :: stream, field
      integer(c_int), value :: mask
      integer(c_size_t)     :: num_bits
    end function zfp_write_header_c
    function zfp_read_header_c(stream, field, mask) result(num_bits)&
        bind(c, name="zfp_read_header")
      import :: c_ptr, c_int, c_size_t
      type(c_ptr), value    :: stream, field
      integer(c_int), value :: mask
      integer(c_size_t)     :: num_bits
    end function zfp_read_header_c
  end interface

contains

  !> Need to pad, ZFP uses 4^3 blocks.
  elemental function zfp_padded_dim(n) result(np)
    integer, intent(in) :: n
    integer             :: np
    np = ((n+3)/4)*4
  end function zfp_padded_dim

  !> Theorem 5.2 in https://doi.org/10.1137/18M1168832 states that for finite,
  !> normal data q (and not too close to the underflow limit), if p is at most
  !> some value depending on the float type, then
  !> |Q-q| <= K_p m|q|, and they describe this K_p.
  !> Now m|q| <= M|q|, so |Q-q| <= K_p M|q|.
  !> Our allowed |Q-q| is >= rel_tol rel_eps M|q|, since |q| >= 0.
  !> Now if we choose p such that K_p <= rel_tol rel_eps, then
  !>   actual |Q-q| <= K_p M|q| <= rel_tol rel_eps M|q| <= allowed |Q-q|.
  !> Here K_p M|q| <= allowed |Q-q| gives an upper limit on the required p, and
  !> this function returns the smallest said p for our criterion, or 64 if not
  !> applicable.
  pure function zfp_guaranteed_prec(rel_tol, rel_eps, write_dp) result(p)
    double precision, intent(in) :: rel_tol, rel_eps
    logical, intent(in)          :: write_dp
    integer                      :: p

    ! mantissa bits, block integer bits, dimension
    integer          :: n_mant, q_int
    integer, parameter :: d = 3
    double precision :: eps_mant, eps_int, eps_p, k_l, k_p

    n_mant = merge(53, 24, write_dp)
    q_int = merge(62, 30, write_dp)
    eps_mant = 2.0d0**(1-n_mant)
    eps_int = 2.0d0**(1-q_int)
    k_l = 7.0d0/4.0d0*(2**d-1)
    do p = 1, q_int-2*d+2
      eps_p = 2.0d0**(1-p)
      k_p = (15.0d0/4.0d0)**d*((1+eps_mant)*(8.0d0/3.0d0*eps_p+&
          eps_int*(1+8.0d0/3.0d0*eps_p)*(k_l*(1+eps_int)+1))+eps_mant)
      if (k_p <= rel_tol*rel_eps) return
    end do
    p = 64
  end function zfp_guaranteed_prec

  !> Worst case (compression ratio 1) number of bytes of a compressed field,
  !> with header. (nx, ny, nz) are unpadded.
  function zfp_max_field_nbytes(nx, ny, nz, write_dp, prec) result(nbytes)
    integer, intent(in) :: nx, ny, nz, prec
    logical, intent(in) :: write_dp
    integer(kind=8)     :: nbytes

    integer(kind=1), target :: scratch(64)
    type(zFORp_bitstream)   :: bitstream
    type(zFORp_stream)      :: stream
    type(zFORp_field)       :: field
    integer                 :: iprec

    field = zFORp_field_3d(c_null_ptr,&
        merge(zFORp_type_double, zFORp_type_float, write_dp),&
        zfp_padded_dim(nx), zfp_padded_dim(ny), zfp_padded_dim(nz))
    bitstream = zFORp_bitstream_stream_open(c_loc(scratch), int(size(scratch), 8))
    stream = zFORp_stream_open(bitstream)
    iprec = zFORp_stream_set_precision(stream, prec)

    ! zFORp_stream_maximum_size describes the field data. Add the header bits,
    ! but round to the word size. (x+63)/64 is ceiling.
    nbytes = zFORp_stream_maximum_size(stream, field)+&
        ((zfORp_header_max_bits+63)/64)*8

    call zFORp_stream_close(stream)
    call zFORp_bitstream_stream_close(bitstream)
    call zFORp_field_free(field)
  end function zfp_max_field_nbytes

  !> Size trial_buf and best_buf for the worst-case stream of an nx*ny*nz
  !> field (compression ratio 1 and precision 64) when the shape changes.
  subroutine reserve_streams(nx, ny, nz, write_dp)
    integer, intent(in) :: nx, ny, nz
    logical, intent(in) :: write_dp

    if (all(stream_shape == [nx,ny,nz]) .and. (stream_dp .eqv. write_dp))&
        return
    stream_shape = [nx,ny,nz]
    stream_dp = write_dp
    stream_nbytes = zfp_max_field_nbytes(nx, ny, nz, write_dp, 64)
    if (allocated(trial_buf)) deallocate(trial_buf, best_buf)
    allocate(trial_buf(stream_nbytes), best_buf(stream_nbytes))
  end subroutine reserve_streams

  !> Compress an already padded field. The header goes first.
  function compress_padded(field_ptr, scalar_type, px, py, pz, prec, buf,&
      buf_start, buf_size) result(nbytes)
    type(c_ptr), intent(in)     :: field_ptr
    integer, intent(in)         :: scalar_type, px, py, pz, prec
    integer(kind=8), intent(in) :: buf_start, buf_size
    integer(kind=1), target, intent(inout) :: buf(buf_size)
    integer(kind=8)             :: nbytes

    type(zFORp_bitstream) :: bitstream
    type(zFORp_stream)    :: stream
    type(zFORp_field)     :: field
    integer               :: iprec
    integer(kind=8)       :: header_bits

    field = zFORp_field_3d(field_ptr, scalar_type, px, py, pz)
    bitstream = zFORp_bitstream_stream_open(&
      c_loc(buf(buf_start)), buf_size-buf_start+1)
    stream = zFORp_stream_open(bitstream)
    iprec = zFORp_stream_set_precision(stream, prec)
    header_bits = zfp_write_header_c(&
        transfer(stream, c_null_ptr),&
        transfer(field, c_null_ptr),&
        int(zFORp_header_full, c_int))
    if (header_bits == 0) call mpistop("mod_zfp: writing zfp header failed")
    nbytes = zFORp_compress(stream, field)
    if (nbytes == 0) call mpistop("mod_zfp: zfp compression failed")

    call zFORp_stream_close(stream)
    call zFORp_bitstream_stream_close(bitstream)
    call zFORp_field_free(field)
  end function compress_padded

#:for K, FTYPE, ZTYPE, IS_DP in [&
  ('dp', 'double precision', 'zFORp_type_double', '.true.'), &
  ('sp', 'real(kind=4)', 'zFORp_type_float', '.false.')]

  !> Find the smallest p satisfying our criterion.
  !> Returns the stream's byte count.
  !> The given prec is the first guess for p on entry if in [1, 64], otherwise
  !> we make a guess based on rel_tol. On return prec is p.
  !> Each step compresses, decompresses and measures the error, taken as
  !> nonincreasing in p. From the first guess the search steps away by 1, 2,
  !> 4, etc., until the outcome flips, then bisects. It takes 2 steps when the
  !> guess is right, a few more when it is close, at most ~13. Converges faster
  !> than simple bisection, typically takes 3 steps, although bisection has a
  !> better worst case of log2(64) = 6 steps.
  !> p_max = zfp_guaranteed_prec always satisfies the inequality, so it is
  !> accepted without measuring.
  !> *: The smallest p is found when compressed size increases monotonically
  !>    with p, which is almost always true. If false, a solution to the
  !>    inequality is still found, but may not be optimal.
  function zfp_compress_field_adaptive_${K}$(w, nx, ny, nz, rel_tol, rel_eps,&
      prec, buf, buf_start, buf_size) result(nbytes)
    integer, intent(in)          :: nx, ny, nz
    ${FTYPE}$, intent(in)        :: w(nx,ny,nz)
    double precision, intent(in) :: rel_tol, rel_eps
    integer, intent(inout)       :: prec
    integer(kind=8), intent(in)  :: buf_start, buf_size
    integer(kind=1), target, intent(inout) :: buf(buf_size)
    integer(kind=8)              :: nbytes

    integer(kind=1), allocatable :: swap(:)
    integer          :: i, j, k, px, py, pz, p, p0, p_max, lo, hi, step
    integer(kind=8)  :: trial_nbytes, best_nbytes
    double precision :: l_max, rel_tol_measured
    logical          :: pass

    px = zfp_padded_dim(nx)
    py = zfp_padded_dim(ny)
    pz = zfp_padded_dim(nz)

    if (allocated(pad_${K}$)) then
      if (any(shape(pad_${K}$) /= [px,py,pz]))&
        deallocate(pad_${K}$, dec_${K}$)
    end if
    if (.not. allocated(pad_${K}$))&
      allocate(pad_${K}$(px,py,pz), dec_${K}$(px, py, pz))
    call reserve_streams(nx,ny,nz, ${IS_DP}$)

    ! Pad by edge replication on the right. It's important to keep the
    ! exponent bits uniform over the data, it improves compressability.
    do k = 1, pz
    do j = 1, py
    do i = 1, px
      pad_${K}$(i,j,k) = w(min(i, nx), min(j, ny), min(k, nz))
    end do
    end do
    end do

    l_max = maxval(abs(dble(w)))

    ! lo: the largest  precision known to fail
    ! hi: the smallest precision known to pass
    lo = 0
    hi = 65
    p_max = zfp_guaranteed_prec(rel_tol, rel_eps, ${IS_DP}$)
    p0 = prec
    if (p0 < 1 .or. p0 > 64) then
      ! We estimate p0. We expect rel_tol >= c*2^-p for p bitplanes and c some
      ! constant. Pattern appears to hold quite well for reasonable values of
      ! rel_tol, and we find c around 6 for the doubleGEM3D MHD setup, so using
      ! that for now. This only really matters if no estimate is given by prec.
      p0 = max(1, ceiling(log(6.0d0/rel_tol)/log(2.0d0)))
    end if
    p0 = min(p0, p_max)
    p = p0
    step = 1
    best_nbytes = 0

    do
      trial_nbytes = compress_padded(c_loc(pad_${K}$), ${ZTYPE}$,&
          px, py, pz, p, trial_buf, 1_8, stream_nbytes)
      if (p == p_max) then
        pass = .true.
      else
        rel_tol_measured = rel_tol_measured_${K}$(trial_nbytes, w, nx, ny, nz,&
            l_max, rel_eps)
        pass = rel_tol_measured <= rel_tol
      end if

      if (pass) then
        ! Keep the stream of the last one that passes, so that we don't have
        ! to recompress at the end. Instead of copying, just swap the pointers.
        best_nbytes = trial_nbytes
        call move_alloc(trial_buf, swap)
        call move_alloc(best_buf, trial_buf)
        call move_alloc(swap, best_buf)
      end if
      ! 3 modes while converging:
      !   1: hi = 65, moving -> geometrically
      !   2: lo = 0,  moving <- geometrically
      !   3: [lo,hi] in [1,64], bisecting
      if (pass) then
        ! Passed, so at most this p.
        hi = p
      else
        ! Failed, so at least this p.
        lo = p
      end if
      ! converged
      if (hi == lo+1) exit
      if (hi == 65) then
        ! mode 1
        p = min(p_max, p0+step)
        step = 2*step
      else if (lo == 0) then
        ! mode 2
        p = max(1, p0-step)
        step = 2*step
      else
        ! mode 3
        p = (lo+hi)/2
      end if
    end do

    if (buf_start+best_nbytes-1 > buf_size)&
        call mpistop("mod_zfp: compressed stream exceeds the field buffer")
    buf(buf_start:buf_start+best_nbytes-1) = best_buf(1:best_nbytes)
    nbytes = best_nbytes
    prec = hi
  end function zfp_compress_field_adaptive_${K}$

  !> Decompress the trial_buf stream and measure the smallest effective
  !> rel_tol it satisfies, i.e.
  !>   |Q-q|/(|q|+rel_eps*max|q|),
  !> the max taken over the block. This is then to be compared to the desired
  !> rel_tol.
  function rel_tol_measured_${K}$(stream_nbytes, w, nx, ny, nz, l_max, rel_eps)&
      result(rel_tol_measured)
    integer(kind=8), intent(in)  :: stream_nbytes
    integer, intent(in)          :: nx, ny, nz
    ${FTYPE}$, intent(in)        :: w(nx,ny,nz)
    double precision, intent(in) :: l_max, rel_eps
    double precision             :: rel_tol_measured

    type(zFORp_bitstream) :: bitstream
    type(zFORp_stream)    :: stream
    type(zFORp_field)     :: field
    integer(kind=8)       :: header_bits, nb
    integer               :: i, j, k
    double precision      :: q, q_measured

    bitstream = zFORp_bitstream_stream_open(c_loc(trial_buf), stream_nbytes)
    stream = zFORp_stream_open(bitstream)
    field = zFORp_field_alloc()
    header_bits = zfp_read_header_c(&
        transfer(stream, c_null_ptr),&
        transfer(field, c_null_ptr),&
        int(zFORp_header_full, c_int))
    if (header_bits == 0) call mpistop("mod_zfp: reading zfp header failed")
    call zFORp_field_set_pointer(field, c_loc(dec_${K}$))
    nb = zFORp_decompress(stream, field)
    if (nb == 0) call mpistop("mod_zfp: zfp decompression failed")
    call zFORp_stream_close(stream)
    call zFORp_bitstream_stream_close(bitstream)
    call zFORp_field_free(field)

    rel_tol_measured = 0.0d0
    do k = 1, nz
    do j = 1, ny
    do i = 1, nx
      q = dble(w(i,j,k))
      q_measured = dble(dec_${K}$(i,j,k))
      ! Careful with l_max = 0.
      rel_tol_measured = max(rel_tol_measured,&
          abs(q_measured-q)/max(abs(q)+rel_eps*l_max, tiny(1.0d0)))
    end do
    end do
    end do
  end function rel_tol_measured_${K}$

#:endfor

#:endif

end module mod_zfp
