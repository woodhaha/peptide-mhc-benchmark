-- Wrap CJK character runs (Chinese author names) in \hbox{} for LaTeX/PDF so
-- xeCJK does not break a name across lines. Other formats (docx) are unchanged.
function Str(el)
  if FORMAT:match('latex') and el.text:match('[\228-\233][\128-\191]') then
    return pandoc.RawInline('latex', '\\hbox{' .. el.text .. '}')
  end
end
