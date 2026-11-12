-- Original adapter. All input paths arrive as argv data, never executable text.
on run argv
    set appPath to item 1 of argv
    set inputPath to item 2 of argv
    set outDir to item 3 of argv
    set documentKind to item 4 of argv
    set inFile to (POSIX file inputPath) as alias
    set inputName to name of (info for inFile)
    -- Terminology belongs to the installed, version-tested ChemDraw interface.
    using terms from application "/Applications/ChemDraw 23.1.2.app"
        tell application appPath
            with timeout of 60 seconds
                set oldIDs to id of documents
                open inFile
                set ownedID to id of document 1
                if oldIDs contains ownedID then error "Import did not create a new owned document"
                if name of document 1 is not inputName then error "Import identity mismatch"
                set d to document 1
                -- ChemDraw 23 exposes IDs but does not resolve document id N reliably.
                -- Guard the indexed reference before every mutation.
                if id of d is not ownedID then error "Document changed during job"
                save d in (POSIX file (outDir & "/native.cdxml")) as "ChemDraw XML"
                if id of d is not ownedID then error "Document changed during job"
                save d in (POSIX file (outDir & "/native.cdx")) as "ChemDraw"
                if id of d is not ownedID then error "Document changed during job"
                save d in (POSIX file (outDir & "/preview.pdf")) as "PDF"
                if documentKind is "molecule" then
                    if id of d is not ownedID then error "Document changed during job"
                    save d in (POSIX file (outDir & "/native.mol")) as "MDL Molfile"
                end if
                if id of d is not ownedID then error "Document changed during job"
                close d saving no
                open my asAlias(outDir & "/native.cdx")
                set d to document 1
                set reopenedID to id of d
                if oldIDs contains reopenedID then error "Reopen did not create an owned document"
                if name of d is not "native.cdx" then error "Reopened name mismatch"
                save d in (POSIX file (outDir & "/reopened.cdxml")) as "ChemDraw XML"
                if documentKind is "molecule" then
                    if id of d is not reopenedID then error "Document changed during job"
                    save d in (POSIX file (outDir & "/reopened.mol")) as "MDL Molfile"
                end if
                if id of d is not reopenedID then error "Document changed during job"
                close d saving no
                return "Exported and reopened owned scratch documents"
            end timeout
        end tell
    end using terms from
end run

on asAlias(p)
    return (POSIX file p) as alias
end asAlias
