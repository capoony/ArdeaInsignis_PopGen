-- promote_title.lua
-- Extracts the first H1 heading as document title and removes it from the body.
-- All other headings are shifted up one level (## -> #, ### -> ##, etc.).

function Pandoc(doc)
    local title_inlines = nil
    local new_blocks = {}
    local consumed = false

    for _, block in ipairs(doc.blocks) do
        if not consumed and block.t == "Header" and block.level == 1 then
            title_inlines = block.content
            consumed = true
        else
            if block.t == "Header" and block.level > 1 then
                block.level = block.level - 1
            end
            table.insert(new_blocks, block)
        end
    end

    if title_inlines then
        doc.meta["title"] = pandoc.MetaInlines(title_inlines)
    end

    return pandoc.Pandoc(new_blocks, doc.meta)
end
