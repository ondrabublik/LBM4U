cmake_minimum_required(VERSION 3.16)
project(cLBMnet CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
	set(CMAKE_BUILD_TYPE Release)
endif()

option(LBM_FP32 "Store the distribution functions in single precision" OFF)
option(LBM_BUILD_TESTS "Build the unit tests" ON)

set(CORE_SOURCES
	Collision.cpp
	Deflate.cpp
	Block.cpp
	BlockBasic.cpp
	BlockFreeSurface.cpp
	BlockFreeSurfaceLagrangeParticles.cpp
	BlockFreeSurfaceLagrangeNoSphereParticles.cpp
	BlockFreeSurfaceLagrangeFibers.cpp
	BlockFreeSurfaceEulerParticlesFVM.cpp
	BlockFreeSurfaceEulerNoSphereParticlesFVM.cpp
	BlockFreeSurfaceEulerParticlesLBM.cpp
	BlockFreeSurfaceEulerNoSphereParticlesLBM.cpp
	BlockFreeSurfaceEulerFiberODFLBM.cpp
	SpheroidOrientation.cpp
	OrientationGrid.cpp
	LagrangeParticles.cpp
	LagrangeNoSphereParticles.cpp
	LagrangeFibers.cpp
	MarchingCubes.cpp
	Mesh.cpp
	SimulationIO.cpp)

add_library(lbmcore STATIC ${CORE_SOURCES})
target_include_directories(lbmcore PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
if(LBM_FP32)
	target_compile_definitions(lbmcore PUBLIC LBM_FP32)
endif()

if(MSVC)
	# OpenMP 3.1 features (atomic write) need the LLVM runtime of MSVC
	target_compile_options(lbmcore PUBLIC /openmp:llvm /W3 /permissive- /utf-8)
	target_compile_definitions(lbmcore PUBLIC _CRT_SECURE_NO_WARNINGS)
else()
	find_package(OpenMP REQUIRED)
	target_link_libraries(lbmcore PUBLIC OpenMP::OpenMP_CXX)
	target_compile_options(lbmcore PRIVATE -Wall -Wno-sign-compare -Wno-unused-variable -Wno-unused-but-set-variable)
	if(MINGW)
		# self contained executables (no libgomp/libstdc++ DLLs needed)
		set(LBM_STATIC_LINK -static)
	endif()
endif()

add_executable(cLBMnet main.cpp)
target_link_libraries(cLBMnet PRIVATE lbmcore ${LBM_STATIC_LINK})

if(LBM_BUILD_TESTS)
	enable_testing()
	add_executable(lbm_tests
		tests/main.cpp
		tests/TestCase.cpp
		tests/test_core.cpp
		tests/test_single_phase.cpp
		tests/test_free_surface.cpp
		tests/test_refinement.cpp
		tests/test_particles.cpp
		tests/test_nosphere.cpp
		tests/test_euler_nosphere.cpp
		tests/test_euler_nosphere_lbm.cpp
		tests/test_fiber_odf.cpp
		tests/test_fiber_odf_mesh.cpp)
	target_link_libraries(lbm_tests PRIVATE lbmcore ${LBM_STATIC_LINK})
	add_test(NAME lbm_tests COMMAND lbm_tests WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

	# local tools (not in the repository): data of the particle test report and the particle study
	if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/tools/particle_report/driver.cpp)
		add_executable(particle_report_data tools/particle_report/driver.cpp tests/TestCase.cpp)
		target_link_libraries(particle_report_data PRIVATE lbmcore ${LBM_STATIC_LINK})
	endif()
	if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/tools/particle_study/study.cpp)
		add_executable(particle_study tools/particle_study/study.cpp tests/TestCase.cpp)
		target_link_libraries(particle_study PRIVATE lbmcore ${LBM_STATIC_LINK})
	endif()
	if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/tools/nosphere_study/study.cpp)
		add_executable(nosphere_study tools/nosphere_study/study.cpp tests/TestCase.cpp)
		target_link_libraries(nosphere_study PRIVATE lbmcore ${LBM_STATIC_LINK})
	endif()
	if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/tools/nosphere3_study/study.cpp)
		add_executable(nosphere3_study tools/nosphere3_study/study.cpp tests/TestCase.cpp)
		target_link_libraries(nosphere3_study PRIVATE lbmcore ${LBM_STATIC_LINK})
	endif()
endif()
