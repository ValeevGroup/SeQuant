Installation Guide
==================

Short Version
-------------
To build and install :code:`SeQuant`, run the following commands in the source directory:

.. code-block:: bash

    cmake -B build -S .
    cmake --build build
    cmake --build build --target install


Prerequisites
-------------

Mandatory
~~~~~~~~~

* `CMake <https://cmake.org/>`_ 3.28 or later
* `C++20 compatible compiler <https://en.cppreference.com/w/cpp/compiler_support#cpp20>`_
* `Boost <https://www.boost.org/>`_ 1.81 or later (1.85 or later with MSVC)
* `Range-V3 <https://github.com/ericniebler/range-v3.git>`_ 0.12.0 or later
* `Eigen3 <http://eigen.tuxfamily.org/>`_ 3.0 or later
* `libperm <https://github.com/Krzmbrzl/libPerm>`_
* `polymorphic_variant <https://github.com/Krzmbrzl/polymorphic_variant>`_
* `Utfcpp <https://github.com/nemtrif/utfcpp>`_ 4.0 or later
* `DTL <https://github.com/cubicdaiya/dtl>`_ 1.12 or later - only used for unit tests
* `CLI11 <https://github.com/CLIUtils/CLI11>`_ 2.0 or later - only used for external interface
* `spdlog <https://github.com/gabime/spdlog>`_ - only used for external interface
* `nlohmann::json <https://github.com/nlohmann/json>`_ 3.0 or later - only used for external interface

.. note:: SeQuant can download and build Boost if configured with :code:`Boost_FETCH_IF_MISSING=ON`, but the use of Boost provided by the system package manager is recommended. The following non-header-only Boost libraries are required, hence Boost must be configured/built:

    * :code:`Boost.Regex`
    * :code:`Boost.Locale`


Optional
~~~~~~~~
* `TiledArray <https://github.com/ValeevGroup/tiledarray.git>`_ - for building coupled-cluster evaluation tests

.. note:: If not found, SeQuant can download and build all dependencies other than CMake and the C++ compiler, provided `git <https://git-scm.com/>`_
   is available on the system.


Useful CMake Variables
----------------------

.. list-table::
   :widths: 35 20 45
   :class: wrap-ids
   :header-rows: 1

   * - CMake Variable
     - Default
     - Description
   * - `CMAKE_CXX_COMPILER <https://cmake.org/cmake/help/latest/variable/CMAKE_LANG_COMPILER.html#variable:CMAKE_%3CLANG%3E_COMPILER>`_
     -
     - Specifies the C++ compiler to use.
   * - `CMAKE_PREFIX_PATH <https://cmake.org/cmake/help/latest/variable/CMAKE_PREFIX_PATH.html>`_
     -
     - This semicolon-separated list specifies search paths for dependencies (Boost, Range-V3, etc.).
   * - `CMAKE_INSTALL_PREFIX <https://cmake.org/cmake/help/latest/variable/CMAKE_INSTALL_PREFIX.html>`_
     -
     - The installation path for SeQuant.
   * - SEQUANT_TESTS
     - `BUILD_TESTING <https://cmake.org/cmake/help/latest/variable/BUILD_TESTING.html>`_
     - Enables test targets, e.g. ``check-sequant``.
   * - SEQUANT_SKIP_LONG_TESTS
     - OFF
     - Skip long test cases within unit and integration tests. ``Debug`` configurations always skip them, regardless of
       this option.
   * - SEQUANT_OPTIMIZE_ARBITRARY_PRECISION_COSTS
     - OFF
     - Count costs in :code:`optimize()` in arbitrary precision instead of 128-bit integers. Slower, but the costs cannot overflow. Compilers without
       a 128-bit integer (e.g. MSVC) always use arbitrary precision.
   * - SEQUANT_BTAS
     - OFF
     - SeQuant will look for (or build) `BTAS tensor library <https://github.com/ValeevGroup/BTAS>`_ and enable its use as an evaluation backend.
   * - SEQUANT_TILEDARRAY
     - OFF
     - SeQuant will look for (or build) `TiledArray tensor framework <https://github.com/ValeevGroup/TiledArray>`_ and enable its use as an evaluation backend.
   * - SEQUANT_TAPP
     - OFF
     - SeQuant will look for (or build)  `TAPP <https://github.com/TAPPorg/reference-implementation>`_ and enable its use as an evaluation backend.
   * - SEQUANT_FETCH_MISSING_DEPENDENCIES
     - ON
     - If set to OFF, SeQuant will not fetch any dependency: a missing one is a configure error naming the package and its minimum version
       (and ``Boost_FETCH_IF_MISSING`` is forced to OFF). DTL, needed by the tests, can then be supplied with
       ``-DDTL_INCLUDE_DIR=<directory containing dtl/dtl.hpp>``; spdlog (``SEQUANT_UTILITIES`` only) cannot be located, so set ``SEQUANT_UTILITIES=OFF``.
   * - SEQUANT_INSTALL_FETCHED_DEPENDENCIES
     - ON
     - Master switch for installing what SeQuant had to fetch. If ON, the fetched primary prerequisites (Range-V3, polymorphic_variant,
       libPerm, nlohmann::json) are installed into ``CMAKE_INSTALL_PREFIX`` alongside SeQuant, and fetched evaluation backends can be
       selected for installation with ``SEQUANT_INSTALL_FETCHED_BACKENDS``. Dependencies that were found are never installed. If OFF,
       nothing fetched is installed: the installed ``sequant-config.cmake`` looks for the prerequisites with ``find_dependency`` and the
       consumer must provide them (e.g. via ``CMAKE_PREFIX_PATH``), and a non-empty ``SEQUANT_INSTALL_FETCHED_BACKENDS`` is a configure error.
   * - SEQUANT_INSTALL_FETCHED_BACKENDS
     - (empty)
     - Semicolon-separated, case-insensitive subset of ``TiledArray;BTAS;TAPP``: the *fetched* evaluation backends to install with SeQuant
       (requires ``SEQUANT_INSTALL_FETCHED_DEPENDENCIES=ON``).
       A fetched backend that is not listed is usable from the build tree but is neither installed nor exported, so the installed SeQuant does not
       provide ``SeQuant::eval::<backend>`` for it. BTAS built as part of a fetched TiledArray is installed only together with TiledArray
       (listing BTAS alone warns).
   * - SEQUANT_OVERWRITE_INSTALLED_DEPENDENCIES
     - OFF
     - By default the install fails rather than overwrite a *different* version of a package already present in the destination
       (``$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}``); the same version passes. If ON, the failure becomes a warning.
   * - SEQUANT_BENCHMARKS
     - ON
     - Enable SeQuant benchmarks.
   * - SEQUANT_MIMALLOC
     - OFF
     - Use `mimalloc <https://github.com/microsoft/mimalloc>`_ for fast memory allocation.
   * - SEQUANT_BUILD_DOCS
     - OFF
     - Enables building of the documentation. See :ref:`documentation-guide` for detailed information.
   * - SEQUANT_PYTHON
     - OFF
     - Enables building of Python bindings. Changes the default of ``SEQUANT_ASSERT_BEHAVIOR`` to ``THROW`` (see below).
   * - SEQUANT_USE_SYSTEM_BOOST_HASH
     - ON
     - Use system Boost for hashing? Set to OFF to make hashing independent of Boost, thus value-portable
   * - SEQUANT_IWYU
     - OFF
     - Whether to use the `include-what-you-use <https://github.com/include-what-you-use/include-what-you-use>`_ tool (if found)
   * - Boost_FETCH_IF_MISSING
     - ON
     - If set to ON, SeQuant will download and build Boost if it is not found by ``find_package(Boost ...)``; this is not recommended.
   * - ENABLE_TBB
     - OFF
     - Enable `TBB <https://en.wikipedia.org/wiki/Threading_Building_Blocks>`_ as an optional prerequisite for C++'s `parallel STL
       <https://en.cppreference.com/w/cpp/algorithm/execution_policy_tag_t>`_
   * - SEQUANT_CONTEXT_MANIPULATION_THREADSAFE
     - ON
     - If set to `OFF` the default context must be initialized and manipulated from single thread only (most users will want to do this).
   * - SEQUANT_ASSERT_BEHAVIOR
     - ``THROW`` if ``SEQUANT_PYTHON=ON``; otherwise ``IGNORE`` in ``Release`` and ``MinSizeRel`` mode, ``ABORT`` otherwise
     - Controls how assertions within SeQuant's code are handled. Valid options are ``ABORT``, ``THROW`` and ``IGNORE``. The latter disables
       assertions, whereas the former keep them active and either abort the program or throw an exception on violation respectively.
       ``SEQUANT_ENFORCE`` checks remain active in all three modes: they follow the configured assertion behavior, except that
       ``IGNORE`` makes them throw ``sequant::Exception`` on failure.
       Failure diagnostics include the checked condition, source file, line number, and enclosing function.
       The Python bindings need ``THROW`` so that a failed check raises a Python exception instead of aborting the interpreter
       or going unnoticed; configuring with ``SEQUANT_PYTHON=ON`` and any other value emits a warning.
       On the first configure of a build directory this also seeds the corresponding option of the dependencies SeQuant builds
       from source: ``TA_ASSERT_POLICY`` of TiledArray (which in turn seeds ``BTAS_ASSERT_POLICY`` of the BTAS it builds), or
       ``BTAS_ASSERT_POLICY`` of BTAS when SeQuant builds BTAS itself (``SEQUANT_TILEDARRAY=OFF``). As with any cached option,
       an explicit ``-DTA_ASSERT_POLICY=...``/``-DBTAS_ASSERT_POLICY=...`` wins, and a later change of ``SEQUANT_ASSERT_BEHAVIOR``
       does not re-seed them: set them explicitly, or use a fresh build directory.
   * - SEQUANT_LTO
     - context-dependent — see Description
     - Controls whether SeQuant will be built with `link-time optimizations (LTO) <https://en.wikipedia.org/wiki/Link-time_optimization>`_ in
       non-debug builds (`CMAKE_BUILD_TYPE` != `Debug`). Left unset, it defaults per target type: `ON` for static libraries if the compiler
       supports "fat" LTO objects, `OFF` otherwise; `ON` for other target types (shared libs, executables, etc.); `OFF` for all targets when
       SeQuant is consumed as a subproject. Set to `ON` or `OFF` explicitly to override the per-target-type default for all SeQuant targets;
       an explicit setting is honored regardless of whether SeQuant is the top-level project.


Configuring and Building
------------------------

To configure and build SeQuant, you can use various CMake variables to customize the build process. These variables can be set using the :code:`-D` flag when running the :code:`cmake` command. For example:

.. code-block:: bash

    cmake -B build -S . -D<VARIABLE_NAME>=<VALUE>

Now you can build SeQuant by running the following command in the source directory:

.. code-block:: bash

    cmake --build build
    cmake --build build --target check-sequant # for testing
    cmake --build build --target install


What the Install Adds to the Prefix
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Besides SeQuant itself, the default install also installs the primary prerequisites that SeQuant had to fetch (Range-V3,
polymorphic_variant, libPerm, nlohmann::json) into :code:`CMAKE_INSTALL_PREFIX`; the configure output lists them, e.g.
:code:`SeQuant will install these fetched dependencies (and what they install themselves) into <prefix>: range-v3 0.12.0, ...`.
Dependencies found on the system are never installed. Note that :code:`CMAKE_FIND_NO_INSTALL_PREFIX` is ON by default, so a
dependency already in :code:`CMAKE_INSTALL_PREFIX` is found only if that prefix is on :code:`CMAKE_PREFIX_PATH` (or
:code:`<pkg>_DIR` is set); otherwise it is fetched again and reinstalled.

* Fetched evaluation backends are installed only if listed in :code:`SEQUANT_INSTALL_FETCHED_BACKENDS`. A fetched backend that is
  not listed is neither installed nor exported, so a project that exports targets linking :code:`SeQuant::eval::<backend>` must list it.
* The install first stages itself into a scratch directory under the build directory and enumerates every CMake package
  (by its package version file) that it is about to install, including what the fetched dependencies install in turn
  (e.g. MADNESS with TiledArray); it prints that list, e.g. :code:`SeQuant installs these packages into <prefix>: ...`, and
  refuses to overwrite a different version of any of them already in the destination unless
  :code:`SEQUANT_OVERWRITE_INSTALLED_DEPENDENCIES=ON`. Instead, upgrade or remove the installed copy, make SeQuant use it instead
  of fetching (put its prefix on :code:`CMAKE_PREFIX_PATH`, or set :code:`<pkg>_DIR`, and reconfigure), or install into a
  different prefix. A package without a version file, or one with the same version but different contents (e.g. another
  commit of TiledArray's :code:`1.0.0`), is not detected.
* :code:`SEQUANT_INSTALL_FETCHED_DEPENDENCIES=OFF` installs SeQuant alone, backends included; packagers who want no fetching at all
  should set :code:`SEQUANT_FETCH_MISSING_DEPENDENCIES=OFF`.
* Known gap: Boost built from source (:code:`Boost_FETCH_IF_MISSING`) is installed by its own build system and is not covered
  by the configure summary or :code:`SEQUANT_INSTALL_FETCHED_DEPENDENCIES`; the overwrite check sees it only if its files go
  through SeQuant's install script.


Windows
----------

SeQuant needs more stack space than the 1 MB that Windows reserves per thread by default (Linux and macOS typically
provide 8 MB). SeQuant's own executables are therefore linked with :code:`/STACK:8388608`, and executables using
SeQuant must be linked with an equivalent stack reserve too, e.g. via
:code:`target_link_options(<target> PRIVATE /STACK:8388608)`. This reserve is the default for every thread of the
program; threads created with an explicit stack size that call into SeQuant need a comparable size.


Versioning
----------

SeQuant uses `calendar versioning <https://calver.org/>`_: ``YY.N`` for a release, where ``YY`` is the two-digit year
and ``N`` counts the releases within that year starting from 0, and ``YY.N.P`` for the ``P``-th patch release of
``YY.N``; e.g. ``26.2`` is the third release of 2026 and ``26.2.1`` its first patch release. Releases up to ``2.2.0``
used `semantic versioning <https://semver.org/>`_; ``26.2`` is the first calendar-versioned release. Since a version
is just a dot-separated sequence of integers, ``find_package(SeQuant 26.2)`` and similar version requirements work as
usual. See :ref:`release-guide` for details.
