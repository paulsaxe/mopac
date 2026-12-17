! Molecular Orbital PACkage (MOPAC)
! Copyright 2021 Virginia Polytechnic Institute and State University
!
! Licensed under the Apache License, Version 2.0 (the "License");
! you may not use this file except in compliance with the License.
! You may obtain a copy of the License at
!
!    http://www.apache.org/licenses/LICENSE-2.0
!
! Unless required by applicable law or agreed to in writing, software
! distributed under the License is distributed on an "AS IS" BASIS,
! WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
! See the License for the specific language governing permissions and
! limitations under the License.

module diis_for_MOZYME_C
!
!  PROTOTYPE: Pulay (DIIS / Anderson) mixing of the sparse MOZYME Fock matrix.
!
!  Each SCF iteration maps an input Fock matrix F_in (used by DIAGG to rotate the
!  LMOs) to an output Fock matrix F_out (BUILDF, from the new density).  The
!  residual is r = F_out - F_in; it is zero at self-consistency.  With the last
!  m pairs (F_out_i, r_i), the next input is
!
!     F_in(next) = sum_i c_i F_out_i,  c minimizing |sum_i c_i r_i|,  sum_i c_i = 1.
!
!  The residual is used instead of the usual commutator FP - PF because the
!  commutator of two sparse matrices is expensive, and the LMO-basis error
!  (the occupied-virtual Fock elements) changes basis every iteration.
!
!  Controlled, for the prototype, by environment variables:
!    MOZ_DIIS=m         history length (0 or unset: off)
!    MOZ_DIIS_START=n   first iteration at which mixing is applied (default 2)
!    MOZ_DIIS_EXTRAP=1  keep the three-point density extrapolation (default: off while DIIS is on)
!    MOZ_DIIS_SINGLE=1  store the history in single precision
!    MOZ_DIIS_PRINT=1   print the weights and residual norm each iteration
!
  implicit none
  integer :: diis_max = 0, diis_start = 2, nstored = 0, newest = 0, n_vec = 0
  logical :: diis_on = .false., keep_extrap = .false., single = .false., print_diis = .false., &
    configured = .false.
  double precision, allocatable :: fin(:), fh(:,:), rh(:,:)
  real, allocatable :: fh4(:,:), rh4(:,:)
  double precision :: last_rnorm = 0.d0
contains

  subroutine diis_mozyme_configure()
    character(len=32) :: v
    integer :: l, st
    if (configured) return
    configured = .true.
    call get_environment_variable("MOZ_DIIS", v, l, st)
    if (st == 0 .and. l > 0) read (v(:l), *) diis_max
    call get_environment_variable("MOZ_DIIS_START", v, l, st)
    if (st == 0 .and. l > 0) read (v(:l), *) diis_start
    call get_environment_variable("MOZ_DIIS_EXTRAP", v, l, st)
    keep_extrap = (st == 0 .and. l > 0 .and. v(1:1) == "1")
    call get_environment_variable("MOZ_DIIS_SINGLE", v, l, st)
    single = (st == 0 .and. l > 0 .and. v(1:1) == "1")
    call get_environment_variable("MOZ_DIIS_PRINT", v, l, st)
    print_diis = (st == 0 .and. l > 0 .and. v(1:1) == "1")
    diis_on = (diis_max > 0)
  end subroutine diis_mozyme_configure

  subroutine diis_mozyme_reset()
    nstored = 0
    newest = 0
  end subroutine diis_mozyme_reset

  subroutine diis_mozyme_save_input(f, n)
!  Keep F_in, the Fock matrix DIAGG has just used, before BUILDF overwrites it
    integer, intent(in) :: n
    double precision, intent(in) :: f(n)
    integer :: i
    if (.not. diis_on) return
    if (allocated(fin)) then
      if (size(fin) /= n) deallocate(fin)
    end if
    if (.not. allocated(fin)) allocate(fin(n))
!$omp parallel do schedule(static)
    do i = 1, n
      fin(i) = f(i)
    end do
!$omp end parallel do
  end subroutine diis_mozyme_save_input

  subroutine diis_mozyme_step(f, n, iw)
!
!  On entry f is F_out; on exit it is the mixed F_in for the next iteration.
!
    integer, intent(in) :: n, iw
    double precision, intent(inout) :: f(n)
    integer :: i, j, k, m, info, slot, idx(64)
    double precision :: b(65,65), rhs(65), s, scale, c(64)
    integer :: ipiv(65)
    if (.not. diis_on .or. .not. allocated(fin)) return
    if (size(fin) /= n) then           ! pattern changed: start again
      nstored = 0
      newest = 0
      return
    end if
    if (n_vec /= n .or. .not. (allocated(fh) .or. allocated(fh4))) then
      if (allocated(fh)) deallocate(fh, rh)
      if (allocated(fh4)) deallocate(fh4, rh4)
      if (single) then
        allocate(fh4(n, diis_max), rh4(n, diis_max))
      else
        allocate(fh(n, diis_max), rh(n, diis_max))
      end if
      n_vec = n
      nstored = 0
      newest = 0
    end if
!
!  Store F_out and r = F_out - F_in in the ring buffer
!
    newest = mod(newest, diis_max) + 1
    nstored = min(nstored + 1, diis_max)
    slot = newest
    if (single) then
!$omp parallel do schedule(static)
      do i = 1, n
        fh4(i, slot) = real(f(i))
        rh4(i, slot) = real(f(i) - fin(i))
      end do
!$omp end parallel do
    else
!$omp parallel do schedule(static)
      do i = 1, n
        fh(i, slot) = f(i)
        rh(i, slot) = f(i) - fin(i)
      end do
!$omp end parallel do
    end if
    m = nstored
    do k = 1, m                         ! idx(1) is the oldest
      idx(k) = mod(newest - m + k - 1 + diis_max, diis_max) + 1
    end do
    if (m < 2) return                   ! nothing to mix yet: f = F_out
!
!  B_ij = r_i . r_j
!
    do i = 1, m
      do j = 1, i
        s = 0.d0
        if (single) then
!$omp parallel do schedule(static) reduction(+:s)
          do k = 1, n
            s = s + dble(rh4(k, idx(i)))*dble(rh4(k, idx(j)))
          end do
!$omp end parallel do
        else
!$omp parallel do schedule(static) reduction(+:s)
          do k = 1, n
            s = s + rh(k, idx(i))*rh(k, idx(j))
          end do
!$omp end parallel do
        end if
        b(i, j) = s
        b(j, i) = s
      end do
    end do
    last_rnorm = sqrt(b(m, m))
    do
      scale = maxval([(b(i, i), i = 1, m)])
      if (scale <= 0.d0) return
      b(:m, :m) = b(:m, :m)/scale
      b(m+1, :m) = -1.d0
      b(:m, m+1) = -1.d0
      b(m+1, m+1) = 0.d0
      rhs(:m) = 0.d0
      rhs(m+1) = -1.d0
      call dgesv(m+1, 1, b, 65, ipiv, rhs, 65, info)
      if (info == 0) exit
!
!  Singular: drop the oldest vector and try again
!
      m = m - 1
      if (m < 2) return
      idx(:m) = idx(2:m+1)
      nstored = m
      do i = 1, m
        do j = 1, m
          s = 0.d0
          if (single) then
!$omp parallel do schedule(static) reduction(+:s)
            do k = 1, n
              s = s + dble(rh4(k, idx(i)))*dble(rh4(k, idx(j)))
            end do
!$omp end parallel do
          else
!$omp parallel do schedule(static) reduction(+:s)
            do k = 1, n
              s = s + rh(k, idx(i))*rh(k, idx(j))
            end do
!$omp end parallel do
          end if
          b(i, j) = s
        end do
      end do
    end do
    c(:m) = rhs(:m)
    if (print_diis) write (iw, "(a,es10.3,a,10f8.3)") "  DIIS |r|=", last_rnorm, " c=", c(:m)
!
!  F_in(next) = sum c_i F_out_i
!
    if (single) then
!$omp parallel do schedule(static) private(k, s)
      do i = 1, n
        s = 0.d0
        do k = 1, m
          s = s + c(k)*dble(fh4(i, idx(k)))
        end do
        f(i) = s
      end do
!$omp end parallel do
    else
!$omp parallel do schedule(static) private(k, s)
      do i = 1, n
        s = 0.d0
        do k = 1, m
          s = s + c(k)*fh(i, idx(k))
        end do
        f(i) = s
      end do
!$omp end parallel do
    end if
  end subroutine diis_mozyme_step
end module diis_for_MOZYME_C
