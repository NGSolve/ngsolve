set(NGSOLVE_USE_MKL $<BOOL:${USE_MKL}>)
configure_file(config/config.py ${CMAKE_CURRENT_BINARY_DIR}/config.py @ONLY)

if(NETGEN_USE_PYTHON)
    install (FILES
            ${CMAKE_CURRENT_BINARY_DIR}/config.py
            config/__init__.py
            config/__main__.py
            DESTINATION ${NGSOLVE_INSTALL_DIR_PYTHON}/ngsolve/config/
            COMPONENT ngsolve
            )

    install (FILES convert/__init__.py convert/__main__.py
            DESTINATION ${NGSOLVE_INSTALL_DIR_PYTHON}/ngsolve/convert/
            COMPONENT ngsolve
            )
    install (FILES convert/extract/extract_gf.py
            DESTINATION ${NGSOLVE_INSTALL_DIR_PYTHON}/ngsolve/convert/extract/
            COMPONENT ngsolve
            )

    add_subdirectory(solvers)
    install (FILES
            __expr.py internal.py __console.py webgui.py
            __init__.py utils.py eigenvalues.py meshes.py
            krylovspace.py nonlinearsolvers.py bvp.py preconditioners.py timing.py TensorProductTools.py
            ngs2petsc.py ngscxx.py directsolvers.py timestepping.py
            _scikit_build_core_dependencies.py solve_implementation.py lazy_solve.py ngsmetal.py
            ngscuda.py gpu.py
            DESTINATION ${NGSOLVE_INSTALL_DIR_PYTHON}/ngsolve
            COMPONENT ngsolve
            )

# build stub files for the nanobind modules (stubgen.py is installed by netgen)
if(BUILD_STUB_FILES)
  install(CODE "\
  set(ENV{PYTHONPATH} ${CMAKE_INSTALL_PREFIX}/${NGSOLVE_INSTALL_DIR_PYTHON}:${NETGEN_PYTHON_DIR})\n \
  execute_process(COMMAND ${NETGEN_PYTHON_EXECUTABLE} -m pyngcore.stubgen -q -r -m ngsolve -O ${CMAKE_INSTALL_PREFIX}/${NGSOLVE_INSTALL_DIR_PYTHON}/ngsolve)\n \
  ")
endif(BUILD_STUB_FILES)

endif(NETGEN_USE_PYTHON)
