option(SEQUANT_BUILD_DOCS "Build SeQuant documentation using Doxygen and Sphinx" OFF)
add_feature_info(BUILD_DOCS SEQUANT_BUILD_DOCS "Build SeQuant documentation. Doxygen and Sphinx are required.")
option(SEQUANT_BUILD_DOCS_API_BREATHE "Use Doxygen/Breathe to generate API docs (slower than pure Doxygen, but is built into Sphinx docs)" OFF)

if (SEQUANT_BUILD_DOCS)
    # Main documentation targets
    add_custom_target_subproject(sequant doc)

    # Find Python for Sphinx dependencies
    find_package(Python 3.9 COMPONENTS Interpreter REQUIRED)

    find_package(Doxygen ${SEQUANT_OLDEST_DOXYGEN_VERSION} REQUIRED)

    include(FetchContent)
    FetchContent_Declare(
        doxygen-awesome-css
        URL https://github.com/jothepro/doxygen-awesome-css/archive/refs/tags/v2.4.1.zip
    )
    FetchContent_MakeAvailable(doxygen-awesome-css)

    # Save the location the files were cloned into
    # This allows us to get the path to doxygen-awesome.css
    FetchContent_GetProperties(doxygen-awesome-css SOURCE_DIR AWESOME_CSS_DIR)

    set(SEQUANT_DOXYGEN_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/.doxygen")
    set(SEQUANT_DOXYGEN_OUTPUT_DIR "${CMAKE_CURRENT_BINARY_DIR}/.doxygen")

    file(REAL_PATH "${SEQUANT_DOXYGEN_SOURCE_DIR}" SEQUANT_DOXYGEN_SOURCE_DIR)
    file(REAL_PATH "${SEQUANT_DOXYGEN_OUTPUT_DIR}" SEQUANT_DOXYGEN_OUTPUT_DIR)

    file(MAKE_DIRECTORY "${SEQUANT_DOXYGEN_OUTPUT_DIR}")

    if (SEQUANT_BUILD_DOCS_API_BREATHE)
        set(SEQUANT_DOXYGEN_BUILD_HTML NO)
        set(SEQUANT_DOXYGEN_BUILD_XML YES)
    else()
        set(SEQUANT_DOXYGEN_BUILD_HTML YES)
        set(SEQUANT_DOXYGEN_BUILD_XML NO)
    endif()

    # Configure Doxyfile
    configure_file(
        ${SEQUANT_DOXYGEN_SOURCE_DIR}/Doxyfile.in
        ${SEQUANT_DOXYGEN_OUTPUT_DIR}/Doxyfile @ONLY
    )

    doxygen_add_docs(
        doxygen-sequant
        COMMENT "Generating API documentation via Doxygen"
        CONFIG_FILE "${SEQUANT_DOXYGEN_OUTPUT_DIR}/Doxyfile"
    )


    # Ensure the config file installed via sphinx-cmake pip package can be found
    if ("${Python_EXECUTABLE}" MATCHES "(.+)/bin/python[^/]*")
        list(APPEND CMAKE_PREFIX_PATH "${CMAKE_MATCH_1}")
    endif()


    set(SEQUANT_SPHINX_DOCS_DIR "${CMAKE_CURRENT_SOURCE_DIR}")
    set(SEQUANT_SPHINX_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/.sphinx")
    set(SEQUANT_SPHINX_BUILD_DIR "${CMAKE_CURRENT_BINARY_DIR}/.sphinx")
    set(SEQUANT_SPHINX_HTML_DIR ${CMAKE_CURRENT_BINARY_DIR}/html)

    # Directories need to exist in order for REAL_PATH to work properly
    file(MAKE_DIRECTORY "${SEQUANT_SPHINX_BUILD_DIR}")
    file(MAKE_DIRECTORY "${SEQUANT_SPHINX_HTML_DIR}")

    file(REAL_PATH "${SEQUANT_SPHINX_DOCS_DIR}" SEQUANT_SPHINX_DOCS_DIR)
    file(REAL_PATH "${SEQUANT_SPHINX_SOURCE_DIR}" SEQUANT_SPHINX_SOURCE_DIR)
    file(REAL_PATH "${SEQUANT_SPHINX_BUILD_DIR}" SEQUANT_SPHINX_BUILD_DIR)
    file(REAL_PATH "${SEQUANT_SPHINX_HTML_DIR}" SEQUANT_SPHINX_HTML_DIR)

    set(SEQUANT_SPHINX_API_DOCS_DIR "${SEQUANT_SPHINX_DOCS_DIR}/api")
    if (EXISTS "${SEQUANT_SPHINX_API_DOCS_DIR}")
        # Delete the API reference pages of an earlier build, so that they
        # are gone if SEQUANT_BUILD_DOCS_API_BREATHE is now OFF (when it is
        # ON, sphinx-api-sequant writes them afresh before every Sphinx run)
        file(REMOVE_RECURSE "${SEQUANT_SPHINX_API_DOCS_DIR}")
    endif()


    # Check required Python modules from requirements.txt
    file(STRINGS ${SEQUANT_SPHINX_SOURCE_DIR}/requirements.txt SEQUANT_SPHINX_RAW_MODULES)

    set(SEQUANT_SPHINX_PYTHON_MODULES "")
    set(MODULE_SKIP_CHECK_REGEX "^(sphinx-cmake|sphinx-design)$")
    foreach (module ${SEQUANT_SPHINX_RAW_MODULES})
        string(REGEX REPLACE "#.*" "" module_clean ${module})  # Remove comments
        string(STRIP ${module_clean} module_clean)  # Remove whitespace
        if (NOT "${module_clean}" STREQUAL "" AND NOT "${module_clean}" MATCHES "${MODULE_SKIP_CHECK_REGEX}")
            list(APPEND SEQUANT_SPHINX_PYTHON_MODULES ${module_clean})
        endif ()
    endforeach ()

    set(SEQUANT_SPHINX_MISSING_MODULES "")
    foreach(module ${SEQUANT_SPHINX_PYTHON_MODULES})
        execute_process(
                COMMAND ${Python_EXECUTABLE} -c "import ${module}"
                RESULT_VARIABLE module_result
                ERROR_QUIET
        )
        if(NOT module_result EQUAL 0)
            list(APPEND SEQUANT_SPHINX_MISSING_MODULES ${module})
        endif()
    endforeach()

    if (SEQUANT_SPHINX_MISSING_MODULES)
        message(FATAL_ERROR
                "The following Python modules required for Sphinx documentation are missing:\n"
                "  ${SEQUANT_SPHINX_MISSING_MODULES}\n"
                "Run the following command to install them:\n"
                "  '${Python_EXECUTABLE} -m pip install -r ${CMAKE_CURRENT_SOURCE_DIR}/.sphinx/requirements.txt'\n"
        )
    endif ()


    # Find Sphinx for documentation generation
    find_package(Sphinx REQUIRED)


    set(SEQUANT_SPHINX_DEPENDENCIES
            "DEPENDS" "doxygen-sequant"
    )
    if (SEQUANT_BUILD_DOCS_API_BREATHE)
        # Generate the Breathe pages of the API reference from the Doxygen XML;
        # remove the previous ones, and the HTML built from them, first so that
        # no stale page lingers (Sphinx rebuilds every page anyway, see FRESH_ENV)
        add_custom_target(sphinx-api-sequant
            COMMAND ${CMAKE_COMMAND} -E rm -rf "${SEQUANT_SPHINX_API_DOCS_DIR}" "${SEQUANT_SPHINX_HTML_DIR}"
            COMMAND ${Python_EXECUTABLE} "${SEQUANT_SPHINX_SOURCE_DIR}/generate_api.py"
                    "${SEQUANT_DOXYGEN_OUTPUT_DIR}/xml" "${SEQUANT_SPHINX_API_DOCS_DIR}" SeQuant
            COMMENT "Generating API reference pages from Doxygen XML"
            VERBATIM
        )
        add_dependencies(sphinx-api-sequant doxygen-sequant)
        set(SEQUANT_SPHINX_DEPENDENCIES
                "DEPENDS" "sphinx-api-sequant"
        )
        set(SEQUANT_SPHINX_EXTRA_EXTENSIONS "'breathe',")
        set(SEQUANT_SPHINX_BREATHE_PROJECTS "breathe_projects = {\"SeQuant\": \"${SEQUANT_DOXYGEN_OUTPUT_DIR}/xml\"}")
        set(SEQUANT_API_REFERENCE_CONTENT "API Reference
=============

.. include:: api/toctree.inc

See the :ref:\`genindex\` for a complete index of all classes, functions, and namespaces.")
    else()
        # Link to standalone Doxygen HTML documentation
        set(SEQUANT_API_REFERENCE_CONTENT "API Reference
=============

The complete API reference is available as standalone Doxygen-generated documentation.

.. raw:: html

   <div class=\"admonition note\">
   <p class=\"admonition-title\">View API Documentation</p>
   <p>Click the link below to view the full API reference:</p>
   <p><a href=\"../.doxygen/html/index.html\" target=\"_blank\" class=\"reference external\">Open API Documentation</a></p>
   </div>")
    endif()

    # Configure API reference page (generated in source directory but gitignored)
    configure_file(
            ${CMAKE_CURRENT_SOURCE_DIR}/api.rst.in
            ${SEQUANT_SPHINX_DOCS_DIR}/api.rst @ONLY
    )

    # Configure Sphinx conf.py
    string(TIMESTAMP CURRENT_YEAR "%Y")
    configure_file(
            ${SEQUANT_SPHINX_SOURCE_DIR}/conf.py.in
            ${SEQUANT_SPHINX_BUILD_DIR}/conf.py @ONLY
    )


    sphinx_add_docs(
        sphinx-sequant
        COMMENT "Generating HTML documentation via Sphinx"
        WORKING_DIRECTORY "${SEQUANT_SPHINX_BUILD_DIR}"
        BUILDER html
        SOURCE_DIRECTORY "${SEQUANT_SPHINX_DOCS_DIR}"
        CONFIG_DIRECTORY "${SEQUANT_SPHINX_BUILD_DIR}"
        OUTPUT_DIRECTORY "${SEQUANT_SPHINX_HTML_DIR}"
        ${SEQUANT_SPHINX_DEPENDENCIES}
        FRESH_ENV
    )

    # Add Sphinx to main documentation target
    add_dependencies(doc-sequant sphinx-sequant)

    if (SEQUANT_BUILD_DOCS_API_BREATHE)
        # Test the page generator, and fail if a C++ role in the documentation
        # does not resolve
        add_custom_target(sphinx-check-sequant
            COMMAND ${Python_EXECUTABLE} -B -m unittest discover -s "${SEQUANT_SPHINX_SOURCE_DIR}" -p "test_*.py"
            COMMAND ${Python_EXECUTABLE} "${SEQUANT_SPHINX_SOURCE_DIR}/check_api_docs.py"
                    "${SEQUANT_SPHINX_HTML_DIR}" "${SEQUANT_SPHINX_API_DOCS_DIR}"
            COMMENT "Checking the API reference and the C++ roles of the documentation"
            VERBATIM
        )
        add_dependencies(sphinx-check-sequant sphinx-sequant)
    endif()

    # `html` is a standard GNU target: https://www.gnu.org/prep/standards/html_node/Standard-Targets.html#Standard-Targets
    add_custom_target_subproject(sequant html DEPENDS doc-sequant)
endif()

add_subdirectory(examples)
