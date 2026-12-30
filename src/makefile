include ../config.mk
include source.files
include target.mk

OBJECTS := $(addprefix $(builddir)/,$(F90SOURCE:.F90=.o))
executable := $(builddir)/$(TARGET)
stamp := $(builddir)/.enkf_ms.flags
# Former local modules now supplied by EnKF_analysis (or renamed to avoid
# its m_assimilation). Remove obsolete objects and module interfaces when
# reusing an older build directory: the local .mod files would shadow the
# library interfaces, even if the old objects are no longer linked.
retired_modules := m_assimilation m_ies m_scaling m_costfunction m_ies_steplength
retired_files := $(foreach suffix,.o .mod .f90,$(addprefix $(builddir)/,$(addsuffix $(suffix),$(retired_modules))))

.PHONY: all $(TARGET) libs install check clean clean-libs new source depend tags
all: options $(executable)
$(TARGET): $(executable)
libs: $(analysislib) $(samplinglib)

$(stamp): FORCE | $(builddir)
	@rm -f $(retired_files)
	@printf '%s\n' 'EnKF_analysis shared modules v1' '$(CF90)' '$(COMPILER)' '$(COMPILE_FLAGS)' '$(LINK_FLAGS)' \
	    '$(LIBDIR)' '$(LIBS)' '$(analysisdir)' '$(samplingdir)' > "$@.tmp"
	@if ! cmp -s "$@.tmp" "$@"; then mv -f "$@.tmp" "$@"; else rm -f "$@.tmp"; fi

# Separate module trees prevent collisions and make clean safe.
# Re-enter each submake to detect changes to its source or configuration.
$(analysislib): FORCE | options
	$(MAKE) -C "$(analysisdir)/lib" BUILD="$(analysisbuild)" COMPILER="$(COMPILER)" \
	    CF90="$(CF90)" DEBUG=$(DEBUG) FFLAGS="$(FFLAGS) $(REALFLAGS) $(OMPFLAGS)" \
	    CPPFLAGS="$(DEFINES)" CPPARCH= CPPMODEL= F90FLG="$(F90FLG)" SHOW_OPTIONS=0
	@test -f "$(analysisbuild)/m_ies.mod" && test -f "$(analysisbuild)/m_scaling.mod" && \
	    test -f "$(analysisbuild)/m_ies_steplength.mod" && test -f "$(analysisbuild)/m_costfunction.mod" || \
	    { echo 'EnKF_analysis is too old; update to commit 898a8fe or later.' >&2; exit 1; }

$(samplinglib): FORCE | options
	$(MAKE) -C "$(samplingdir)/lib" BUILD="$(samplingbuild)" COMPILER="$(COMPILER)" \
	    CF90="$(CF90)" DEBUG=$(DEBUG) PRECISION=double FFLAGS="$(FFLAGS) $(OMPFLAGS)" \
	    CPPFLAGS="$(DEFINES)" CPPARCH= CPPMODEL= F90FLG="$(F90FLG)" SHOW_OPTIONS=0

$(builddir)/%.o: %.F90 makefile ../config.mk $(stamp) $(analysislib) $(samplinglib) | $(builddir) options
	cd "$(builddir)" && $(CF90) $(COMPILE_FLAGS) -I"$(analysisbuild)" -I"$(samplingbuild)" \
	    -c "$(abspath $<)" -o "$@"

include depends.file

$(executable): $(OBJECTS) $(analysislib) $(samplinglib)
	$(LD) $(LINK_FLAGS) -o "$@" $(OBJECTS) "$(analysislib)" "$(samplinglib)" $(LIBDIR) $(LIBS)

install: $(executable)
	mkdir -p "$(BINDIR)"
	install -m 755 "$(executable)" "$(BINDIR)/$(TARGET)"

check: $(executable)
	bash ../test/regression/run.sh "$(executable)" "$(CF90)" "$(COMPILE_FLAGS)" \
	    "$(LINK_FLAGS)" "$(analysisbuild)" "$(samplingbuild)" "$(LIBDIR) $(LIBS)" "$(builddir)"

clean:
	rm -f $(retired_files) $(OBJECTS) $(addprefix $(builddir)/,$(shell printf '%s\n' $(F90SOURCE) | \
	    sed -e '/^main\.F90$$/d' -e 's/\.F90$$/.mod/' | tr A-Z a-z)) "$(executable)" "$(stamp)" "$(builddir)/m_set_random_seed2.o" "$(builddir)/m_set_random_seed2.mod"
clean-libs:
	$(MAKE) -C "$(analysisdir)/lib" clean BUILD="$(analysisbuild)" SHOW_OPTIONS=0
	$(MAKE) -C "$(samplingdir)/lib" clean BUILD="$(samplingbuild)" SHOW_OPTIONS=0 COMPILER="$(COMPILER)" PRECISION=double

new: source
	$(MAKE) depend
source:
	sh ../bin/mksource.sh > source.files.tmp
	@if ! cmp -s source.files.tmp source.files; then mv -f source.files.tmp source.files; else rm -f source.files.tmp; fi
depend:
	perl ../bin/mkdepend_linux.pl $(F90SOURCE) > depends.file.tmp
	@if ! cmp -s depends.file.tmp depends.file; then mv -f depends.file.tmp depends.file; else rm -f depends.file.tmp; fi
tags:
	ctags *.F90
