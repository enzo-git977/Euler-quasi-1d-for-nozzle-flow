module Module_preprocess

contains

! ----------------------------------------------------------------------
! METHODES
! ----------------------------------------------------------------------

subroutine Condition_initiale(x_i,An,w)
! ===========================================================================================
! Calcul des conditions initiales avec Ma amont Pi et Ti 
! ===========================================================================================
! Parametres globaux 
use Module_parametres, only : N, gamma, Pt0, Tt0, r, M0, L, i_BC, o_BC
! Declarations	  
  implicit none
  double precision,dimension(-1:),intent(in)    :: x_i  								   ! Variables d'entree
  double precision,dimension(-1:),intent(in)    :: An 									   ! Variables d'entree
  double precision                              :: rho_loc, T_loc, P_loc, u_loc, E_tot_loc ! Variables locales 
  double precision                              :: M_col, M_exit, x_c, M_loc        	   ! Variables locales 
  integer                                       :: i 									   ! Variables locales 
  double precision,dimension(:,-1:),intent(out) :: w 									   ! Variable de sortie
! ===========================================================================================
! Fin des declarations 
	
  ! Milieu de la tuyere
  x_c = L/2.0d0
  
  ! --- LOGIQUE DE DÉCISION DU PROFIL ---
  if (i_BC==1 .and. o_BC==1) then 
      ! CAS SUBSONIQUE PUR (Pression de sortie trop forte pour amorcer)
      M_col  = 0.5d0   ! Le Mach augmente mais reste subsonique
      M_exit = M0      ! Le fluide ralentit dans le divergent
  else if(i_BC==1 .and. o_BC==2) then
	  !  CAS SUBSONIQUE/SUPERSONIQUE
      M_col  = 1.0d0
      M_exit = 3.5d0
  else if(i_BC==2 .and. o_BC==2) then
	! CAS SUPERSONIQUE PUR 
      ! Le fluide ralentit dans le convergent mais reste > 1
      ! Puis réaccélère dans le divergent
      M_col  = max(1.1d0, M0 - 0.5d0) ! On ralentit sans bloquer
      M_exit = M_col + 1.5d0          ! On réaccélère
  else
	  ! Par sécurité : Cas par défaut (Fusée classique)
      M_col  = 1.0d0
      M_exit = 3.5d0
  endif
  
  do i = -1, N+2
      ! --- Construction du profil de Mach ---
      if (x_i(i) <= x_c) then
          ! De l'entrée (M0) au col (M_col)
          M_loc = M0 + (M_col - M0) * (x_i(i) / x_c)
      else
          ! Du col (M_col) à la sortie (M_exit)
          M_loc = M_col + (M_exit - M_col) * ((x_i(i) - x_c) / x_c)
      endif
	  
      ! --- Relations Isentropiques ---
      ! T/Tt0 = (1 + (gamma-1)/2 * M^2)^-1
      T_loc = Tt0 / (1.0d0 + 0.5d0 * (gamma - 1.0d0) * M_loc**2)
      
      ! P/Pt0 = (T/Tt0)^(gamma/(gamma-1))
      P_loc = Pt0 * (T_loc / Tt0)**(gamma / (gamma - 1.0d0))
      
      ! rho = P / (RT)
      rho_loc = P_loc / (r * T_loc)
      
      ! u = M * sqrt(gamma * R * T)
      u_loc = M_loc * dsqrt(gamma * r * T_loc)

      ! --- Remplissage des variables conservatives ---
      E_tot_loc = P_loc / (rho_loc * (gamma - 1.0d0)) + 0.5d0 * u_loc**2

      w(1,i) = rho_loc * An(i)
      w(2,i) = rho_loc * u_loc * An(i)
      w(3,i) = rho_loc * E_tot_loc * An(i)
  enddo
  
 end subroutine Condition_initiale
 
  ! -----------------------------
 
 subroutine Mesh(dx,x_i)
! ===========================================================================================
! Creation du maillage VF cell-centered
! ===========================================================================================
! Parametres globaux 
use Module_parametres, only : N
  implicit none
  double precision,intent(in) 					  :: dx			 ! pas de discretisation
  integer 			 							  :: i 			 ! entier pour calcul de boucles
  double precision,dimension(-1:),intent(out)	  :: x_i		 ! maillage
! ===========================================================================================
! Fin des declarations  
  
  ! Mesh creation
	do i = -1, N+2
		x_i(i) = (i - 0.5D0) * dx		! position de la cell
	enddo

 end subroutine Mesh
 
 ! -----------------------------
 
subroutine Nozzle_geom(dx,x_i,An,Anf)
! ===========================================================================================
! Discretisation de la geometrie de la tuyere
! ===========================================================================================
! Parametres globaux 
use Module_parametres, only : N, i_geo, L
  implicit none
  double precision,intent(in) 					  :: dx			 ! pas de discretisation
  double precision,dimension(-1:),intent(in)	  :: x_i		 ! maillage
  double precision						     	  :: x_f	 	 ! maillage interface
  integer 			 							  :: i 			 ! entier pour calcul de boucles
  double precision, dimension(-1:), intent(out)   :: An   		 ! geom de la tuyere au cells
  double precision, dimension(0:), intent(out)    :: Anf  		 ! geom de la tuyere au Interfaces 
! ===========================================================================================
! Fin des declarations 

! Validate input
  if (i_geo < 1 .or. i_geo > 5) then
     print *, "Error: Invalid i_geo value. Must be between 1 and 7."
     stop
  end if

! Nozzle geometry creation
select case(i_geo)
	case(1)	
		! divergent 
		! --- Aires aux cellules (An) ---
		do i = -1, N+2
			An(i) = 1.398d0 + 0.347d0*dtanh((8.0d0/L)*(x_i(i)-0.5d0*L))
		enddo
		! --- Aires aux INTERFACES (Anf) ---
		do i = 0, N
			x_f = dble(i) * dx  ! Position de l'interface
			Anf(i) = 1.398d0 + 0.347d0*dtanh((8.0d0/L)*(x_f-0.5d0*L))
		enddo
	case(2)
		! Tuyère de Laval 
		! --- Aires aux cellules (An) ---
		do i = -1, N+2
			if (x_i(i) <= 0.5d0*L) then
				An(i) = 1.0d0 + 6.0d0*(x_i(i) - 0.5d0*L)**2
			else
				An(i) = 1.0d0 + 2.0d0*(x_i(i) - 0.5d0*L)**2
			endif
		enddo
		! --- Aires aux Interfaces (Anf) ---
		do i = 0, N
			x_f = dble(i) * dx
			if (x_f <= 0.5d0*L) then
				Anf(i) = 1.0d0 + 6.0d0*(x_f - 0.5d0*L)**2
			else
				Anf(i) = 1.0d0 + 2.0d0*(x_f - 0.5d0*L)**2
			endif
		enddo
	case(3)
		! Tuyère CV/DV
		! --- Aires aux cellules (An) ---
		do i = -1, N+2
			if (x_i(i) <= 0.25d0*L) then
				An(i) = 1.0d0 + 0.1d0*(x_i(i) - 0.25d0*L)**2
			else
				An(i) = 1.0d0 + 2.0d-2*(x_i(i) - 0.25d0*L)**2
			endif
		enddo
		! --- Aires aux Interfaces (Anf) ---
		do i = 0, N
			x_f = dble(i) * dx
			if (x_f <= 0.5d0*L) then
				Anf(i) = 1.0d0 + 0.1d0*(x_f - 0.5d0*L)**2
			else
				Anf(i) = 1.0d0 + 2.0d-2*(x_f - 0.5d0*L)**2
			endif
		enddo	
	case(5)
		!
	case(6)
		! Parabolic nozzle
		! --- Aires aux cellules (An) ---
		do i = -1, N+2
			An(i) = 1.0d0 + 2.2d0*(x_i(i) - 1.5d0)**2
		enddo
		!Acol = minval(An(1:N))  ! Référence unique pour tout le domaine
		! --- Aires aux Interfaces (Anf) ---
		do i = 0, N
			x_f = dble(i) * dx
			Anf(i) = 1.0d0 + 2.2d0*(x_f - 1.5d0)**2
		enddo
	
	
end select
  
 end subroutine Nozzle_geom
 

end module Module_preprocess