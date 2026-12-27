; The prediction engine is installed separately by the app at the first start.
!macro NSIS_HOOK_POSTUNINSTALL
  ${If} $UpdateMode <> 1
  ${AndIf} ${FileExists} "$LOCALAPPDATA\eukgene\*.*"
    MessageBox MB_YESNO|MB_ICONQUESTION "Also delete the prediction engine (about 3 GB)?$\r$\n$LOCALAPPDATA\eukgene$\r$\n$\r$\nYour results are not touched." /SD IDNO IDNO keep_engine
      RMDir /r "$LOCALAPPDATA\eukgene"
    keep_engine:
  ${EndIf}
!macroend
