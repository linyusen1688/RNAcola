# Minimal Sphinx Makefile
SPHINXOPTS    ?=
SPHINXBUILD   ?= python -m sphinx
SOURCEDIR     = .
BUILDDIR      = _build/html

.PHONY: html clean help

html:
	$(SPHINXBUILD) -b html $(SPHINXOPTS) $(SOURCEDIR) $(BUILDDIR)

clean:
	rm -rf $(BUILDDIR)

help:
	@echo "make html   - 生成 HTML 文档"
	@echo "make clean  - 删除生成结果"
