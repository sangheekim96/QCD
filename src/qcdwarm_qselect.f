c23456 (Spacer comment protects fixed-form spacing)
      subroutine qcdupdate_qselect(v, x, n, tau, lambda, vout)
      integer i, j, n, l, r, k
      double precision  v(1:n), x(1:n), vout, tau, lambda
      double precision  tmp, S1, Sx, vpiv, tmp_sum, tmp_w

      S1 = -lambda
      Sx = lambda
      vout = 0
      
      do 10 i=1,n
         if (x(i) .GT. 0) then
            S1 = S1 - x(i)*tau
         else
            S1 = S1 + x(i)*(1-tau)
         endif

         if (v(i) .LT. 0) then
            Sx = Sx+abs(x(i))
         endif
   10 continue

      if (abs(S1+Sx) .LT. lambda) goto 150
      
      ! --- 1. Pre-Filter (Partition around v=0) ---
      i = 1
      j = n
   20 if (i .LE. j) then
   30    if (v(i) .LT. 0) then
            i = i + 1
            goto 30
         endif
   40    if (v(j) .GE. 0) then
            j = j - 1
            goto 40
         endif
         
         if (i .LE. j) then
            tmp = v(i)
            v(i) = v(j)
            v(j) = tmp
            
            tmp = x(i)
            x(i) = x(j)
            x(j) = tmp
            
            i = i + 1
            j = j - 1
         endif
         goto 20
      endif
      
      ! Seed Quickselect boundaries
      if ((S1 + Sx - lambda) .GE. 0) then
         l = 1
         r = j
      else
         S1 = S1 + (Sx - lambda)
         l = i
         r = n
      endif

      ! --- 2. Quickselect (Weighted Median) ---
  100 if (l .LT. r) then
         i = l
         j = r
         vpiv = v((l + r) / 2)

  140    if (v(i) .LT. vpiv) then
            i = i + 1
            goto 140
         endif
  145    if (v(j) .GT. vpiv) then
            j = j - 1
            goto 145
         endif

         if (i .LE. j) then
            tmp = v(i)
            v(i) = v(j)
            v(j) = tmp

            tmp = x(i)
            x(i) = x(j)
            x(j) = tmp

            i = i + 1
            j = j - 1
         endif

         if (i .LE. j) goto 140

         ! Sum weights of Left partition
         tmp_sum = 0
         do 160 k = l, i - 1
            tmp_w = abs(x(k))
            if (v(k) .EQ. 0) tmp_w = tmp_w + 2*lambda
            tmp_sum = tmp_sum + tmp_w
  160    continue

         ! Isolate zero-crossing and shrink boundaries
         if ((S1 + tmp_sum) .GE. 0) then
            r = i - 1
         else
            S1 = S1 + tmp_sum
            l = i
         endif
         goto 100
      endif

      vout = v(l)

  150 return
      end


      subroutine qcdwarm_qselect(x, y, n, p, tau, lambda, b0, bhat, it)
      integer n, p
      integer i, j, k, it, maxit
      double precision x(1:n, 1:p), xj(1:(n+1)), y(1:n), b0(1:p)
      double precision tau, lambda, bhat(1:p), r(1:n), rj(1:n)
      double precision vout, ro(1:(n+1)), tol, bdiff

      do 33 j=1,p
         bhat(j) = b0(j)
   33 continue

      maxit = 100
      tol = 0.0001
      it = 0

   77 continue
      it = it+1
      bdiff = 0

      do 88 i = 1,n
         r(i) = y(i)
         do 99 j=1,p
            r(i) = r(i)-x(i,j)*bhat(j)
   99    continue
   88 continue

      do 66 j=1,p
         do 55 i=1,n
            rj(i) = r(i)+x(i,j)*bhat(j)
            ro(i) = rj(i)/x(i,j)
            xj(i) = x(i,j)
   55    continue
         ro(n+1) = 0
         xj(n+1) = 0

         k = n+1
         vout = 0

         call qcdupdate_qselect(ro, xj, k, tau, lambda, vout)

         bdiff = bdiff+abs(bhat(j)-vout)
         bhat(j) = vout

         do 44 i=1,n
            r(i) = rj(i)-x(i,j)*bhat(j)
   44    continue
   66 continue

      if ((bdiff .GT. tol) .AND. (it .LE. maxit)) goto 77
      return
      end
