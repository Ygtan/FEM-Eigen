if(NOT DEFINED EXE OR NOT EXISTS "${EXE}")
    message(FATAL_ERROR "example_3d_grillage executable not found: ${EXE}")
endif()

# 独立工作子目录：并行 ctest 下不与其他测试或同目录用例争用固定文件名。
set(_testdir "${WORKDIR}/grillage_cli_error")
file(MAKE_DIRECTORY "${_testdir}")
set(_missing "${_testdir}/__missing_grillage_input__.dat")
file(REMOVE "${_missing}")
execute_process(
    COMMAND "${EXE}" "${_missing}"
    RESULT_VARIABLE _rc
    OUTPUT_VARIABLE _out
    ERROR_VARIABLE _err
    TIMEOUT 10
)
if(NOT "${_rc}" STREQUAL "1")
    message(FATAL_ERROR "missing input: expected exit code 1, got '${_rc}'; stderr='${_err}'")
endif()
if("${_err}" STREQUAL "")
    message(FATAL_ERROR "missing input: expected a readable stderr diagnostic")
endif()

set(_bad "${_testdir}/grillage_bad_node.dat")
file(WRITE "${_bad}" "*NODE\n1, 0, 0, 0\n2, 10, 0, 0\n*ELEMENT\n1, BEAM, 1, 1, 99, 0, 0, 0\n*ENDDATA\n")
execute_process(
    COMMAND "${EXE}" "${_bad}"
    RESULT_VARIABLE _bad_rc
    OUTPUT_VARIABLE _bad_out
    ERROR_VARIABLE _bad_err
    TIMEOUT 10
)
file(REMOVE "${_bad}")
if(NOT "${_bad_rc}" STREQUAL "1")
    message(FATAL_ERROR "bad model: expected exit code 1, got '${_bad_rc}'; stderr='${_bad_err}'")
endif()
if("${_bad_err}" STREQUAL "")
    message(FATAL_ERROR "bad model: expected a readable stderr diagnostic")
endif()
