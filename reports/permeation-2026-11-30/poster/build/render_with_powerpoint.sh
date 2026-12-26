#!/bin/zsh
# Render posters with Microsoft PowerPoint itself (the only faithful renderer on this Mac: Quick Look drops
# sub- and superscripts, and there is no LibreOffice). For each .pptx given, PowerPoint opens a copy inside its
# sandbox folder, saves it as PDF, and closes it; the PDF is copied next to the .pptx and a 60 dpi PNG preview
# is written beside it.
#
#   zsh poster/build/render_with_powerpoint.sh poster/pptx/Poster-4_Microkinetic.pptx [more.pptx ...]
#
# Safe alongside your own open presentations: the copy is named <name>__render.pptx and every AppleScript
# reference is by that unique name, so the script never exports, saves or closes any other window.
# PowerPoint opens briefly on screen. Each export has a 150 s limit.
set -e
BOX="$HOME/Library/Containers/com.microsoft.Powerpoint/Data/poster_render"
mkdir -p "$BOX"
for pptx in "$@"; do
  src="${pptx:A}"
  name="${src:t:r}"
  rn="${name}__render.pptx"
  copy="$BOX/$rn"
  pdf="$BOX/${name}__render.pdf"
  # a render copy left open by an earlier run (only this script's own copy) is closed first
  osascript -e "tell application \"Microsoft PowerPoint\" to if (name of every presentation) contains \"$rn\" then close presentation \"$rn\" saving no"
  cp "$src" "$copy"
  rm -f "$pdf"
  cat > "$BOX/export.applescript" <<APPLESCRIPT
tell application "Microsoft PowerPoint"
  open POSIX file "$copy"
  delay 3
  if (name of every presentation) does not contain "$rn" then error "the render copy did not open: $rn"
  set p to presentation "$rn"
  save p in POSIX file "$pdf" as save as PDF
  close p saving no
end tell
APPLESCRIPT
  perl -e 'alarm 150; exec @ARGV' osascript "$BOX/export.applescript"
  cp "$pdf" "${src:h}/$name.pdf"
  pdftoppm -r 60 -png -singlefile "${src:h}/$name.pdf" "${src:h}/${name}_preview" 2>/dev/null
  echo "rendered ${src:h}/$name.pdf and ${name}_preview.png"
done
