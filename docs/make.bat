@ECHO OFF
pushd %~dp0

if "%SPHINXBUILD%" == "" (
    set SPHINXBUILD=python -m sphinx
)

if "%1" == "" goto html
if "%1" == "html" goto html
if "%1" == "clean" goto clean
goto help

:html
%SPHINXBUILD% -b html . _build/html
goto end

:clean
if exist _build rmdir /s /q _build
goto end

:help
echo make html   - generate HTML docs
echo make clean  - remove generated docs

:end
popd
