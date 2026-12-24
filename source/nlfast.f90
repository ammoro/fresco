! Nonlocal (transfer) kernels applied to the wave functions of all channels at
! once. Used by SOURCE (kinds 7 couplings) and RENO (nonorthogonality, kind 8).
!
! The kernel of a channel pair is known on a coarse grid, FNL(k,j): k in steps
! of MR*H in R, j in steps of MLT*H in the displacement R'-R. SOURCE and RENO
! interpolate it to the fine grid for every pair and every iteration. Written
! with the interpolation weights A (in R) and B (in the displacement),
!
!   source_D(i) = sum_C sum_J [ sum_kj A(i,k) FNL_DC(k,j) B(j,J) ] psi_C(i+J)
!               = sum_k A(i,k) sum_Cj FNL_DC(k,j) chi_C(i,j) ,
!   chi_C(i,j)  = sum_J B(j,J) psi_C(i+J) ,
!
! so psi is projected on the coarse grid once per channel, not once per pair,
! and the sum over C and j is a matrix product. The reverse coupling is the
! transpose. The four-point weights and the ranges of the sums are those of
! SOURCE, EXPAND and ECPAND.
module nlfast
implicit none
private
public :: nl_load, nl_apply, nl_new, nl_ready, nl_limit, nolag

logical :: nolag = .false.            ! RENO uses the wave functions of this iteration, not of the last one

logical :: nl_new = .true.           ! file 12 has changed since nl_load
logical :: nl_ready = .false.        ! the kernels of this CC set are in memory
real*8 :: nl_limit = 8d9             ! largest memory for the kernels (bytes)

! Pairs with equal CHNO(:,3) and equal reverse flag form one dense block
type kernel_block
   integer :: kind3 = 0              ! CHNO(:,3): 0,1 nonorthogonality, 2 coupling, +10 complex
   logical :: rev = .false.
   integer :: nd = 0, nc = 0, nll = 0, ncomp = 1
   integer, allocatable :: d(:), c(:)       ! channel numbers "to" and "from"
   real*8, allocatable :: g(:,:,:,:,:)      ! (to, j, from, re/im, k)
end type kernel_block
type(kernel_block), allocatable :: blocks(:)

contains

!----------------------------------------------------------------------
subroutine nl_load(nl, chno, mfnl, nch, nln, nlo)
! Read the kernels of one CC set from file 12. nl_ready = .false. on return if
! they need more memory than nl_limit or hold a case nl_apply does not treat.
integer, intent(in) :: nl, mfnl, chno(mfnl,6), nch, nln, nlo
integer :: inl, ib, nb, d, c, i, j, id, ic, iof(nl), pos_d(nch), pos_c(nch), nll
real*8 :: bytes
real*8, allocatable :: fnl(:,:)
complex*16, allocatable :: fnc(:,:)

nl_new = .false.; nl_ready = .false.
if (allocated(blocks)) deallocate(blocks)
if (nl == 0) return
allocate(blocks(nl))
nb = 0; bytes = 0
do inl = 1, nl
   if (abs(chno(inl,1)) == chno(inl,2)) return
   do ib = 1, nb
      if (blocks(ib)%kind3 == chno(inl,3) .and. (blocks(ib)%rev .eqv. chno(inl,1) > 0)) then
         if (blocks(ib)%nll == chno(inl,4)) exit
      end if
   end do
   if (ib > nb) then
      nb = ib
      blocks(ib)%kind3 = chno(inl,3); blocks(ib)%rev = chno(inl,1) > 0
      blocks(ib)%nll = chno(inl,4)
      if (chno(inl,3) >= 10) blocks(ib)%ncomp = 2
   end if
   iof(inl) = ib
end do
do ib = 1, nb
   pos_d = 0; pos_c = 0
   do inl = 1, nl
      if (iof(inl) == ib) then
         pos_d(abs(chno(inl,1))) = 1; pos_c(chno(inl,2)) = 1
      end if
   end do
   blocks(ib)%nd = sum(pos_d); blocks(ib)%nc = sum(pos_c)
   blocks(ib)%d = pack([(i, i=1,nch)], pos_d == 1)
   blocks(ib)%c = pack([(i, i=1,nch)], pos_c == 1)
   bytes = bytes + 8d0*blocks(ib)%nd*blocks(ib)%nc*nlo*blocks(ib)%nll*blocks(ib)%ncomp
end do
if (bytes > nl_limit) return
do ib = 1, nb
   associate (b => blocks(ib))
      allocate(b%g(b%nd, nlo, b%nc, b%ncomp, b%nll))
      b%g = 0d0
   end associate
end do

allocate(fnl(nln,nlo), fnc(nln,nlo))
rewind 12
do inl = 1, nl
   nll = chno(inl,4)
   associate (b => blocks(iof(inl)))
      d = abs(chno(inl,1)); c = chno(inl,2)
      id = findloc(b%d, d, 1); ic = findloc(b%c, c, 1)
      if (b%ncomp == 1) then
         read(12) ((fnl(i,j), i=1,nll), j=1,nlo)
         do i = 1, nll
            b%g(id,:,ic,1,i) = b%g(id,:,ic,1,i) + fnl(i,:)
         end do
      else
         read(12) ((fnc(i,j), i=1,nll), j=1,nlo)
         do i = 1, nll
            b%g(id,:,ic,1,i) = b%g(id,:,ic,1,i) + dble(fnc(i,:))
            b%g(id,:,ic,2,i) = b%g(id,:,ic,2,i) + aimag(fnc(i,:))
         end do
      end if
   end associate
end do
blocks = blocks(1:nb)
nl_ready = .true.
end subroutine nl_load

!----------------------------------------------------------------------
subroutine nl_apply(kinds, nkinds, fwd_kind, rev_kind, conj_rev, sgn, psi, out, ldp, n, nch, h, lval, &
                    from, to, cut, mr, mlm, mlt, nlc, nlo)
! out_D += sgn * K_DC psi_C   and, for reversible pairs, out_C += sgn * K_DC^T psi_D
!   kinds(1:nkinds)    values of CHNO(:,3) to use
!   fwd_kind, rev_kind a pair of this kind is left out in that direction (-1: none)
!   conj_rev           the reverse kernel is the complex conjugate (RENO)
!   from(c), to(c)     channel c has a wave function, wants its source
!   cut                first points left out
integer, intent(in) :: nkinds, kinds(nkinds), fwd_kind, rev_kind, ldp, n, nch, lval(nch), cut, mr, mlm, mlt, nlc, nlo
logical, intent(in) :: conj_rev, from(nch), to(nch)
real*8, intent(in) :: sgn, h(nch)
complex*16, intent(in) :: psi(ldp,nch)
complex*16, intent(inout) :: out(ldp,nch)
complex*16, parameter :: ci = (0d0,1d0)
real*8 :: b(4,mlm), a(4,mr), p, x, y
integer :: jb(mlm), kf1(mlm), kf2(mlm), kr1(mlm), kr2(mlm)
integer :: ib, j, jj, k, k1, k2, i, i1, i2, ii, m, na, ic, id, nf, ncol, ico, col
real*8, allocatable :: xx(:,:,:,:), yy(:,:,:), rhs(:,:,:), t(:,:,:)
complex*16 :: f, s

do j = 1, mlm
   ! interpolation in the displacement (EXPAND)
   p = (j - 1)/dble(mlt)
   jb(j) = min(max(int(p), 1), nlo - 3)
   p = p - jb(j)
   b(:,j) = weights(p)
   ! ranges of k (SOURCE, forward and reverse)
   jj = j - nlc*mlt - 1
   kf1(j) = max((max(-jj,0) + cut)/mr + 2, 2)
   kf2(j) = (n - max(jj,0) - 5)/mr
   kr1(j) = max((max(jj,0) + cut - jj)/mr + 2, 2)
   kr2(j) = (n - max(-jj,0) - 5 - jj)/mr
end do
do ii = 1, mr
   a(:,ii) = weights((ii - 1)/dble(mr))
end do

do ib = 1, size(blocks)
   associate (q => blocks(ib))
   if (.not. any(kinds == q%kind3)) cycle
   nf = (q%nll - 2)*mr                       ! fine points of the kernel
   na = nlo*q%nc

   if (q%kind3 /= fwd_kind .and. any(to(q%d)) .and. any(from(q%c))) then
      allocate(xx(nlo, q%nc, 2, nf), yy(q%nd, 2, nf), t(nf, 2, nlo))
      do ic = 1, q%nc
         m = q%c(ic)
         if (.not. from(m)) then
            xx(:,ic,:,:) = 0d0; cycle
         end if
         t = 0d0
         f = ci**modulo(lval(m), 4)*sgn*h(m)*sqrt(h(m))
         do j = 1, mlm
            jj = j - nlc*mlt - 1
            i1 = (kf1(j) - 1)*mr + 1; i2 = min(kf2(j), q%nll - 2)*mr
            do k = 1, 4
               if (b(k,j) == 0d0) cycle
               do i = i1, i2
                  t(i,1,jb(j)+k-1) = t(i,1,jb(j)+k-1) + b(k,j)*dble(psi(i+jj,m))
                  t(i,2,jb(j)+k-1) = t(i,2,jb(j)+k-1) + b(k,j)*aimag(psi(i+jj,m))
               end do
            end do
         end do
         do i = 1, nf
            do j = 1, nlo
               xx(j,ic,1,i) = dble(f)*t(i,1,j) - aimag(f)*t(i,2,j)
               xx(j,ic,2,i) = dble(f)*t(i,2,j) + aimag(f)*t(i,1,j)
            end do
         end do
      end do
      do k = 1, q%nll
         ! row k of the kernel feeds the fine intervals k-2 .. k+1
         k1 = max(k - 2, 2); k2 = min(k + 1, q%nll - 2)
         if (k2 < k1) cycle
         i1 = (k1 - 1)*mr + 1; ncol = 2*(k2 - k1 + 1)*mr
         do ico = 1, q%ncomp
            call product_n(q%nd, na, ncol, q%g(1,1,1,ico,k), xx(1,1,1,i1), yy(1,1,i1))
            do i = i1, k2*mr
               ii = mod(i - 1, mr) + 1
               p = a(k - (i - 1)/mr + 1, ii)
               do id = 1, q%nd
                  m = q%d(id)
                  if (.not. to(m)) cycle
                  s = dcmplx(yy(id,1,i), yy(id,2,i))
                  if (ico == 2) s = ci*s
                  out(i,m) = out(i,m) + p*s*ci**modulo(-lval(m), 4)/sqrt(h(m))
               end do
            end do
         end do
      end do
      deallocate(xx, yy, t)
   end if

   if (q%rev .and. q%kind3 /= rev_kind .and. any(to(q%c)) .and. any(from(q%d))) then
      allocate(xx(nlo, q%nc, 2, nf), rhs(q%nd, 2, 4*mr))
      xx = 0d0
      do k = 1, q%nll
         k1 = max(k - 2, 2); k2 = min(k + 1, q%nll - 2)
         if (k2 < k1) cycle
         i1 = (k1 - 1)*mr + 1; ncol = 2*(k2 - k1 + 1)*mr
         do ico = 1, q%ncomp
            do i = i1, k2*mr
               col = i - i1 + 1
               p = a(k - (i - 1)/mr + 1, mod(i - 1, mr) + 1)
               do id = 1, q%nd
                  m = q%d(id)
                  s = 0d0
                  if (from(m)) s = p*sgn*h(m)*sqrt(h(m))*ci**modulo(lval(m), 4)*psi(i,m)
                  if (ico == 2) then
                     s = ci*s
                     if (conj_rev) s = -s
                  end if
                  rhs(id,1,col) = dble(s); rhs(id,2,col) = aimag(s)
               end do
            end do
            call product_t(q%nd, na, ncol, q%g(1,1,1,ico,k), rhs, xx(1,1,1,i1))
         end do
      end do
      allocate(t(nf, 2, nlo))
      do ic = 1, q%nc
         m = q%c(ic)
         if (.not. to(m)) cycle
         do i = 1, nf
            do j = 1, nlo
               t(i,1,j) = xx(j,ic,1,i); t(i,2,j) = xx(j,ic,2,i)
            end do
         end do
         f = ci**modulo(-lval(m), 4)/sqrt(h(m))
         do j = 1, mlm
            jj = j - nlc*mlt - 1
            i1 = (kr1(j) - 1)*mr + 1; i2 = min(kr2(j), q%nll - 2)*mr
            do k = 1, 4
               if (b(k,j) == 0d0) cycle
               do i = i1, i2
                  out(i+jj,m) = out(i+jj,m) + b(k,j)*f*dcmplx(t(i,1,jb(j)+k-1), t(i,2,jb(j)+k-1))
               end do
            end do
         end do
      end do
      deallocate(xx, rhs, t)
   end if
   end associate
end do

contains

pure function weights(p) result(w)
! four-point Lagrange weights for the points -1, 0, 1, 2
   real*8, intent(in) :: p
   real*8 :: w(4)
   w = [-(p - 2)*p*(p - 1)/6, (p + 1)*(p - 2)*(p - 1)/2, -(p + 1)*(p - 2)*p/2, (p + 1)*p*(p - 1)/6]
   where (abs(w) < 1d-14) w = 0d0
end function weights
end subroutine nl_apply

!----------------------------------------------------------------------
! Matrix products. MATMUL needs no library; compile with -fexternal-blas to use DGEMM.
subroutine product_n(m, k, n, a, b, c)
integer, intent(in) :: m, k, n
real*8, intent(in) :: a(m,k), b(k,n)
real*8, intent(out) :: c(m,n)
c = matmul(a, b)
end subroutine product_n

subroutine product_t(m, k, n, a, b, c)
integer, intent(in) :: m, k, n
real*8, intent(in) :: a(m,k), b(m,n)
real*8, intent(inout) :: c(k,n)
c = c + matmul(transpose(a), b)
end subroutine product_t
end module nlfast
