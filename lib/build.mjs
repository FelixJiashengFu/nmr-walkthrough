// Public entry point for CLI, MCP and standalone builds.
import { existsSync, readFileSync, statSync } from 'node:fs';
import { audit } from './provenance.mjs';
import { validate } from './validate.mjs';
export { audit, validate };
export { chemistry, parseFormula, computeDBE, inspectMoleculeGraph } from './chemistry.mjs';

const read = file => readFileSync(new URL(file, import.meta.url), 'utf8');
const hasFile = file => existsSync(new URL(file, import.meta.url));
const mtimeOf = file => {
  try {
    return statSync(new URL(file, import.meta.url)).mtimeMs;
  } catch {
    return 0;
  }
};
const inLang = (v, lang) => (typeof v === 'string' ? v : v?.[lang] || v?.zh || v?.en || '');
const esc = s => s.replace(/[&<>]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;' })[c]);

const DEFAULT_BROWSER_MODULES = ['dsp.mjs', 'predictor.mjs', 'stereo.mjs', 'journal-exporters.mjs'];
const bundleCache = new Map();
const fileCache = new Map();
const modFactoryCache = new Map();
const templateCache = new Map();

function readCached(file, transform = null) {
  const mtime = mtimeOf(file);
  const key = transform ? `${file}:${transform.name}` : file;
  const hit = fileCache.get(key);
  if (hit && hit.mtime === mtime) return hit.value;
  const raw = read(file);
  const value = transform ? transform(raw) : raw;
  fileCache.set(key, { mtime, value });
  return value;
}

// ---------- Safe Zero-Dep CSS Compactor ----------
// Preserves strings ('...' / "..."), calc(+ / -), @media (...) and (...), and descendant :pseudo selectors.
const CSS_FLAGS = new Uint8Array(128);
// bit 1: no space before; bit 2: no space after
for (const ch of '{};,)>~') CSS_FLAGS[ch.charCodeAt(0)] |= 1;
for (const ch of '{};,:(>~') CSS_FLAGS[ch.charCodeAt(0)] |= 2;

function compactCSS(src) {
  const n = src.length;
  const out = [];
  let i = 0;
  let lastCode = 0;
  let pendingSpace = false;
  let segStart = 0;

  const flush = end => {
    if (end > segStart) out.push(src.slice(segStart, end));
  };

  while (i < n) {
    const c = src.charCodeAt(i);
    // Whitespace
    if (c === 32 || c === 9 || c === 10 || c === 13 || c === 12) {
      flush(i);
      pendingSpace = true;
      i++;
      while (i < n) {
        const c2 = src.charCodeAt(i);
        if (c2 === 32 || c2 === 9 || c2 === 10 || c2 === 13 || c2 === 12) i++;
        else break;
      }
      segStart = i;
      continue;
    }
    // Block comment /* ... */
    if (c === 47 && i + 1 < n && src.charCodeAt(i + 1) === 42) {
      flush(i);
      i += 2;
      while (i + 1 < n && !(src.charCodeAt(i) === 42 && src.charCodeAt(i + 1) === 47)) i++;
      i = Math.min(n, i + 2);
      pendingSpace = true;
      segStart = i;
      continue;
    }
    // String literal '...' or "..."
    if (c === 39 || c === 34) {
      if (pendingSpace) {
        if (lastCode && !(lastCode < 128 && (CSS_FLAGS[lastCode] & 2))) out.push(' ');
        pendingSpace = false;
      }
      const quote = c;
      i++;
      while (i < n) {
        const sc = src.charCodeAt(i);
        if (sc === 92) {
          i += 2;
          continue;
        }
        if (sc === quote) {
          i++;
          break;
        }
        i++;
      }
      lastCode = quote;
      continue;
    }
    // Drop redundant trailing ';' before '}'
    if (c === 125 && lastCode === 59) {
      flush(i);
      // Trim trailing ';' from the last pushed chunk
      for (let k = out.length - 1; k >= 0; k--) {
        const s = out[k];
        if (s.length) {
          if (s.charCodeAt(s.length - 1) === 59) out[k] = s.slice(0, -1);
          break;
        }
      }
      segStart = i;
      pendingSpace = false;
      lastCode = 125;
      i++;
      continue;
    }
    if (pendingSpace) {
      const noAfter = lastCode < 128 && (CSS_FLAGS[lastCode] & 2) !== 0;
      const noBefore = c < 128 && (CSS_FLAGS[c] & 1) !== 0;
      if (lastCode && !noAfter && !noBefore) out.push(' ');
      pendingSpace = false;
    }
    lastCode = c;
    i++;
  }
  flush(n);
  return out.join('');
}

// ---------- Safe Zero-Dep State-Machine JS Compactor ----------
// Proper lexer: NEVER alters strings ('...'/"..."), template literals (`...${...}...`), or regex literals (/.../).
// Preserves ASI semantics and operator boundaries (a + +b, a - -b, 1 .toString(), division vs regex).
const JS_REGEX_KW = new Set([
  'return',
  'case',
  'throw',
  'delete',
  'void',
  'typeof',
  'yield',
  'await',
  'in',
  'instanceof',
  'new',
  'else',
  'do',
]);
const JS_STMT_PAREN_KW = new Set(['if', 'while', 'for', 'with']);

// Bitmask for single-char ASCII punctuators:
// 1 = drop newline after, 2 = drop newline before, 4 = allows regex after
const JS_PFLAG = new Uint8Array(128);
for (const ch of ';{,([?:=<>&|^+-*/%.') JS_PFLAG[ch.charCodeAt(0)] |= 1;
for (const ch of '})],;.:?') JS_PFLAG[ch.charCodeAt(0)] |= 2;
for (const ch of ';{},([?:=<>&|^+-*/%!~') JS_PFLAG[ch.charCodeAt(0)] |= 4;

// Character classification table (ASCII 0..127): 1=identStart, 2=identPart, 4=digit, 8=ws, 16=nl
const JS_CHAR = new Uint8Array(128);
for (let c = 65; c <= 90; c++) JS_CHAR[c] = 3; // A-Z
for (let c = 97; c <= 122; c++) JS_CHAR[c] = 3; // a-z
for (let c = 48; c <= 57; c++) JS_CHAR[c] = 6; // 0-9 (identPart | digit)
JS_CHAR[95] = 3; // _
JS_CHAR[36] = 3; // $
JS_CHAR[35] = 1; // # (private field)
JS_CHAR[32] = 8; // space
JS_CHAR[9] = 8; // \t
JS_CHAR[11] = 8; // \v
JS_CHAR[12] = 8; // \f
JS_CHAR[10] = 16; // \n
JS_CHAR[13] = 16; // \r

function isIdentPart(c) {
  return c < 128 ? (JS_CHAR[c] & 2) !== 0 : true;
}

const T_START = 0;
const T_WORD = 1;
const T_NUM = 2;
const T_STR = 3;
const T_TMPL = 4;
const T_REGEX = 5;
const T_PUNCT = 6;

// Packed 32-bit prevMeta layout (single SMI register, zero stack spills):
// bits 0..2  : prevType (0..6)
// bit  3     : dropNlAfter (8)
// bit  4     : allowsRegexAfter (16)
// bit  5     : prevIsRegexKw (32)
// bit  6     : prevIsStmtParenKw (64)
// bit  7     : prevIsIntNum (128)
// bit  8     : prevIsDot (256)
// bit  9     : prevIsCloseBrace (512)
// bit  10    : prevIsLt (1024)
// bit  11    : prevIsDec (2048)
// bits 12..19: prevLastChar (ch << 12)
const M_TYPE = 7;
const M_DROP_AFTER = 8;
const M_REGEX_AFTER = 16;
const M_REGEX_KW = 32;
const M_STMT_PAREN = 64;
const M_INT_NUM = 128;
const M_DOT = 256;
const M_CLOSE_BRACE = 512;
const M_LT = 1024;
const M_DEC = 2048;

function scanTemplateBody(src, n, startIdx) {
  let j = startIdx + 1;
  while (j < n) {
    const tc = src.charCodeAt(j);
    if (tc === 92) {
      j += 2;
      continue;
    }
    if (tc === 96) return -(j + 1);
    if (tc === 36 && j + 1 < n && src.charCodeAt(j + 1) === 123) return j + 2;
    j++;
  }
  return -n;
}

// 5-arg pure SMI separator resolver (100% ARM64 register-passed & TurboFan-inlined)
function jsSepCode(prevMeta, pendNl, pendSp, nextType, nextInfo) {
  const prevType = prevMeta & M_TYPE;
  if (prevType === T_START) return 0;
  if (pendNl) {
    const canDrop =
      (prevType === T_PUNCT && (prevMeta & M_DROP_AFTER) !== 0) ||
      (nextType === T_PUNCT && (nextInfo & 256) !== 0) ||
      ((prevMeta & M_CLOSE_BRACE) !== 0 && (nextInfo & 512) !== 0);
    if (!canDrop) return 2;
    pendSp = 1;
  }
  if (!pendSp) return 0;
  const nextCh = nextInfo & 255;
  const prevWordLike = prevType === T_WORD || prevType === T_NUM;
  const nextWordLike = nextType === T_WORD || nextType === T_NUM;
  if (prevWordLike && nextWordLike) return 1;
  if (prevType === T_WORD && (nextType === T_REGEX || (nextType === T_TMPL && (prevMeta & M_REGEX_KW) !== 0))) return 1;
  if ((prevMeta & M_INT_NUM) !== 0 && nextType === T_PUNCT && nextCh === 46) return 1;
  if (prevType === T_PUNCT) {
    const prevCh = (prevMeta >>> 12) & 255;
    if (nextType === T_PUNCT) {
      if (prevCh === 43 && nextCh === 43) return 1;
      if (prevCh === 45 && nextCh === 45) return 1;
      if (prevCh === 47 && (nextCh === 47 || nextCh === 42)) return 1;
      if ((prevMeta & M_LT) !== 0 && nextCh === 33) return 1;
      if ((prevMeta & M_DEC) !== 0 && nextCh === 62) return 1;
    } else if (prevCh === 47 && nextType === T_REGEX) {
      return 1;
    }
  }
  return 0;
}

function compactJS(src) {
  const n = src.length;
  const out = [];
  const tmplStack = [];
  const parenStack = [];
  let i = 0;
  let segStart = 0;
  let gapStart = -1;
  let prevMeta = T_START | M_REGEX_AFTER;
  let pendSp = 0;
  let pendNl = 0;

  while (i < n) {
    const c = src.charCodeAt(i);
    const cf = c < 128 ? JS_CHAR[c] : 3;

    // 1. Hot path #1: Identifiers & keywords (~50% of all tokens!)
    if ((cf & 1) !== 0) {
      const start = i;
      i++;
      while (i < n) {
        const ic = src.charCodeAt(i);
        if (ic < 128 ? (JS_CHAR[ic] & 2) !== 0 : true) i++;
        else break;
      }
      const len = i - start;
      let nextInfo = c < 128 ? c : 97;
      let meta = T_WORD;
      if (len >= 2 && len <= 10 && c >= 97 && c <= 122) {
        const w = src.slice(start, i);
        if (w === 'else' || w === 'catch' || w === 'finally' || w === 'while') nextInfo |= 512;
        if ((prevMeta & M_DOT) === 0) {
          if (JS_REGEX_KW.has(w)) meta |= M_REGEX_KW;
          if (JS_STMT_PAREN_KW.has(w)) meta |= M_STMT_PAREN;
        }
      }
      if (gapStart >= 0) {
        const sep = jsSepCode(prevMeta, pendNl, pendSp, T_WORD, nextInfo);
        if (!(sep === 1 && start - gapStart === 1 && src.charCodeAt(gapStart) === 32)) {
          if (gapStart > segStart) out.push(src.slice(segStart, gapStart));
          if (sep === 1) out.push(' ');
          else if (sep === 2) out.push('\n');
          segStart = start;
        }
        gapStart = -1;
        pendSp = pendNl = 0;
      }
      prevMeta = meta;
      continue;
    }

    // 2. Hot path #2: Whitespace & newlines (~25% of chars!)
    if ((cf & 24) !== 0 || c === 0xfeff || c === 0x2028 || c === 0x2029) {
      if (gapStart < 0) gapStart = i;
      do {
        const wc = src.charCodeAt(i);
        if (wc === 10 || wc === 13 || wc === 0x2028 || wc === 0x2029) pendNl = 1;
        else if (wc < 128 ? (JS_CHAR[wc] & 8) !== 0 : wc === 0xfeff) pendSp = 1;
        else break;
        i++;
      } while (i < n);
      continue;
    }

    // 3. Numbers: 0x..., 0b..., 0o..., 123, 1.5, .5, 1e-5, 100n
    if ((cf & 4) !== 0 || (c === 46 && i + 1 < n && src.charCodeAt(i + 1) >= 48 && src.charCodeAt(i + 1) <= 57)) {
      if (gapStart >= 0) {
        const sep = jsSepCode(prevMeta, pendNl, pendSp, T_NUM, c);
        if (!(sep === 1 && i - gapStart === 1 && src.charCodeAt(gapStart) === 32)) {
          if (gapStart > segStart) out.push(src.slice(segStart, gapStart));
          if (sep === 1) out.push(' ');
          else if (sep === 2) out.push('\n');
          segStart = i;
        }
        gapStart = -1;
        pendSp = pendNl = 0;
      }
      const start = i;
      let isInt = c !== 46;
      if (c === 48 && i + 1 < n) {
        const c1 = src.charCodeAt(i + 1);
        if (c1 === 120 || c1 === 88 || c1 === 98 || c1 === 66 || c1 === 111 || c1 === 79) {
          isInt = false;
          i += 2;
          while (i < n && isIdentPart(src.charCodeAt(i))) i++;
        } else {
          i++;
        }
      } else {
        i++;
      }
      while (i < n) {
        const nc = src.charCodeAt(i);
        if ((nc >= 48 && nc <= 57) || nc === 95) {
          i++;
        } else if (nc === 46 && src.charCodeAt(start) !== 46 && !(i + 1 < n && src.charCodeAt(i + 1) === 46)) {
          isInt = false;
          i++;
        } else if (nc === 101 || nc === 69) {
          isInt = false;
          i++;
          if (i < n && (src.charCodeAt(i) === 43 || src.charCodeAt(i) === 45)) i++;
        } else if (nc === 110) {
          isInt = false;
          i++;
          break;
        } else {
          break;
        }
      }
      prevMeta = isInt ? T_NUM | M_INT_NUM : T_NUM;
      continue;
    }

    // 4. String literals '...' or "..."
    if (c === 39 || c === 34) {
      if (gapStart >= 0) {
        const sep = jsSepCode(prevMeta, pendNl, pendSp, T_STR, c);
        if (!(sep === 1 && i - gapStart === 1 && src.charCodeAt(gapStart) === 32)) {
          if (gapStart > segStart) out.push(src.slice(segStart, gapStart));
          if (sep === 1) out.push(' ');
          else if (sep === 2) out.push('\n');
          segStart = i;
        }
        gapStart = -1;
        pendSp = pendNl = 0;
      }
      const quote = c;
      i++;
      while (i < n) {
        const sc = src.charCodeAt(i);
        if (sc === 92) {
          i += 2;
          continue;
        }
        if (sc === quote) {
          i++;
          break;
        }
        i++;
      }
      prevMeta = T_STR;
      continue;
    }

    // 5. '/' -> line comment, block comment, regex literal, or division operator
    if (c === 47) {
      const next = i + 1 < n ? src.charCodeAt(i + 1) : 0;
      if (next === 47) {
        if (gapStart < 0) gapStart = i;
        i += 2;
        while (i < n) {
          const lc = src.charCodeAt(i);
          if (lc === 10 || lc === 13 || lc === 0x2028 || lc === 0x2029) break;
          i++;
        }
        continue;
      }
      if (next === 42) {
        if (gapStart < 0) gapStart = i;
        let hasNl = 0;
        i += 2;
        while (i + 1 < n && !(src.charCodeAt(i) === 42 && src.charCodeAt(i + 1) === 47)) {
          const bc = src.charCodeAt(i);
          if (bc === 10 || bc === 13 || bc === 0x2028 || bc === 0x2029) hasNl = 1;
          i++;
        }
        i = Math.min(n, i + 2);
        if (hasNl) pendNl = 1;
        else pendSp = 1;
        continue;
      }
      const pType = prevMeta & M_TYPE;
      const canRegex =
        pType === T_START ||
        (pType === T_WORD && (prevMeta & M_REGEX_KW) !== 0) ||
        (pType === T_PUNCT && (prevMeta & M_REGEX_AFTER) !== 0);
      if (canRegex) {
        if (gapStart >= 0) {
          const sep = jsSepCode(prevMeta, pendNl, pendSp, T_REGEX, 47);
          if (!(sep === 1 && i - gapStart === 1 && src.charCodeAt(gapStart) === 32)) {
            if (gapStart > segStart) out.push(src.slice(segStart, gapStart));
            if (sep === 1) out.push(' ');
            else if (sep === 2) out.push('\n');
            segStart = i;
          }
          gapStart = -1;
          pendSp = pendNl = 0;
        }
        i++;
        let inClass = false;
        while (i < n) {
          const rc = src.charCodeAt(i);
          if (rc === 92) {
            i += 2;
            continue;
          }
          if (rc === 91) inClass = true;
          else if (rc === 93) inClass = false;
          else if (rc === 47 && !inClass) {
            i++;
            break;
          }
          i++;
        }
        while (i < n) {
          const fc = src.charCodeAt(i);
          if ((fc >= 97 && fc <= 122) || (fc >= 65 && fc <= 90)) i++;
          else break;
        }
        prevMeta = T_REGEX;
        continue;
      }
    }

    // 6. Template literal `...`
    if (c === 96) {
      if (gapStart >= 0) {
        const sep = jsSepCode(prevMeta, pendNl, pendSp, T_TMPL, 96);
        if (!(sep === 1 && i - gapStart === 1 && src.charCodeAt(gapStart) === 32)) {
          if (gapStart > segStart) out.push(src.slice(segStart, gapStart));
          if (sep === 1) out.push(' ');
          else if (sep === 2) out.push('\n');
          segStart = i;
        }
        gapStart = -1;
        pendSp = pendNl = 0;
      }
      const res = scanTemplateBody(src, n, i);
      if (res > 0) {
        i = res;
        tmplStack.push(0);
        prevMeta = T_PUNCT | M_DROP_AFTER | M_REGEX_AFTER | (123 << 12);
      } else {
        i = -res;
        prevMeta = T_TMPL;
      }
      continue;
    }

    // 7. Closing '}' of active template literal `${...}` expression
    if (c === 125 && tmplStack.length > 0 && tmplStack[tmplStack.length - 1] === 0) {
      tmplStack.pop();
      if (gapStart >= 0) {
        if (gapStart > segStart) out.push(src.slice(segStart, gapStart));
        segStart = i;
        gapStart = -1;
        pendSp = pendNl = 0;
      }
      const res = scanTemplateBody(src, n, i);
      if (res > 0) {
        i = res;
        tmplStack.push(0);
        prevMeta = T_PUNCT | M_DROP_AFTER | M_REGEX_AFTER | (123 << 12);
      } else {
        i = -res;
        prevMeta = T_TMPL;
      }
      continue;
    }

    // 8. Punctuators & multi-char operators (pure charCodeAt)
    const c1 = i + 1 < n ? src.charCodeAt(i + 1) : 0;
    const c2 = i + 2 < n ? src.charCodeAt(i + 2) : 0;
    let tokLen = 1;
    let pFlags = c < 128 ? JS_PFLAG[c] : 0;
    let lastC = c;
    let extraMeta = c === 46 ? M_DOT : 0;

    if (c === 62 && c1 === 62 && c2 === 62 && i + 3 < n && src.charCodeAt(i + 3) === 61) {
      tokLen = 4; pFlags = 5; lastC = 61;
    } else if ((c === 61 && c1 === 61 && c2 === 61) || (c === 33 && c1 === 61 && c2 === 61)) {
      tokLen = 3; pFlags = 7; lastC = 61;
    } else if (
      (c === 46 && c1 === 46 && c2 === 46) ||
      (c === 62 && c1 === 62 && c2 === 62) ||
      (c === 42 && c1 === 42 && c2 === 61) ||
      (c === 60 && c1 === 60 && c2 === 61) ||
      (c === 62 && c1 === 62 && c2 === 61) ||
      (c === 38 && c1 === 38 && c2 === 61) ||
      (c === 124 && c1 === 124 && c2 === 61) ||
      (c === 63 && c1 === 63 && c2 === 61)
    ) {
      tokLen = 3; pFlags = 5; lastC = c2; extraMeta = 0;
    } else if (
      (c === 61 && c1 === 62) ||
      (c === 61 && c1 === 61) ||
      (c === 33 && c1 === 61) ||
      (c === 60 && c1 === 61) ||
      (c === 62 && c1 === 61) ||
      (c === 38 && c1 === 38) ||
      (c === 124 && c1 === 124) ||
      (c === 63 && c1 === 63)
    ) {
      tokLen = 2; pFlags = 7; lastC = c1;
    } else if (c === 43 && c1 === 43) {
      tokLen = 2; pFlags = 0; lastC = 43;
    } else if (c === 45 && c1 === 45) {
      tokLen = 2; pFlags = 0; lastC = 45; extraMeta = M_DEC;
    } else if (
      (c === 42 && c1 === 42) ||
      (c === 60 && c1 === 60) ||
      (c === 62 && c1 === 62) ||
      (c1 === 61 && (c === 43 || c === 45 || c === 42 || c === 47 || c === 37 || c === 38 || c === 124 || c === 94))
    ) {
      tokLen = 2; pFlags = 5; lastC = c1;
    } else if (c === 63 && c1 === 46 && !(c2 >= 48 && c2 <= 57)) {
      tokLen = 2; pFlags = 3; lastC = 46; extraMeta = M_DOT;
    }

    if (tokLen === 1) {
      if (c === 123 && tmplStack.length > 0) tmplStack[tmplStack.length - 1]++;
      else if (c === 125) {
        if (tmplStack.length > 0) tmplStack[tmplStack.length - 1]--;
        extraMeta |= M_CLOSE_BRACE;
      } else if (c === 60) {
        extraMeta |= M_LT;
      } else if (c === 40) {
        parenStack.push((prevMeta & M_STMT_PAREN) !== 0);
      } else if (c === 41) {
        if (parenStack.length && parenStack.pop()) pFlags |= 4;
      }
    }

    if (gapStart >= 0) {
      const nextInfo = (c < 128 ? c : 0) | ((pFlags & 2) !== 0 ? 256 : 0);
      const sep = jsSepCode(prevMeta, pendNl, pendSp, T_PUNCT, nextInfo);
      if (!(sep === 1 && i - gapStart === 1 && src.charCodeAt(gapStart) === 32)) {
        if (gapStart > segStart) out.push(src.slice(segStart, gapStart));
        if (sep === 1) out.push(' ');
        else if (sep === 2) out.push('\n');
        segStart = i;
      }
      gapStart = -1;
      pendSp = pendNl = 0;
    }
    i += tokLen;
    prevMeta =
      T_PUNCT |
      extraMeta |
      ((pFlags & 1) !== 0 ? M_DROP_AFTER : 0) |
      ((pFlags & 4) !== 0 ? M_REGEX_AFTER : 0) |
      (lastC << 12);
  }

  const endPos = gapStart >= 0 ? gapStart : n;
  if (endPos > segStart) out.push(src.slice(segStart, endPos));
  return out.join('');
}

function compactSafeJS(src) {
  return compactJS(src).replace(/<(\/script)/gi, '<\\$1');
}

function normalizeModKey(specifier) {
  const clean = specifier.replace(/^\.\//, '');
  return './' + clean;
}

function transformEsmToFactory(file, rawSource) {
  if (/\bfrom\s+['"]node:|import\s*\(\s*['"]node:/.test(rawSource)) {
    throw new Error(`Browser-bundled module "${file}" must not import node:* modules`);
  }
  const exported = new Set();
  const extraAssignments = [];

  // Transform static relative imports into lazy __getMod lookups.
  let body = rawSource.replace(
    /^\s*import\s+([\s\S]*?)\s+from\s+['"](\.\/[^'"]+)['"]\s*;?/gm,
    (_, clause, spec) => {
      const key = normalizeModKey(spec);
      const trimmed = clause.trim();
      if (trimmed.startsWith('*')) {
        const ns = trimmed.replace(/^\*\s+as\s+/, '').trim();
        return `const ${ns} = __getMod(${JSON.stringify(key)});`;
      }
      if (trimmed.startsWith('{')) {
        const mapped = trimmed
          .slice(1, -1)
          .replace(/\b([A-Za-z_$][\w$]*)\s+as\s+([A-Za-z_$][\w$]*)\b/g, '$1: $2');
        return `const { ${mapped} } = __getMod(${JSON.stringify(key)});`;
      }
      const m = trimmed.match(/^([A-Za-z_$][\w$]*)\s*,\s*\{([\s\S]*)\}$/);
      if (m) {
        const mapped = m[2].replace(/\b([A-Za-z_$][\w$]*)\s+as\s+([A-Za-z_$][\w$]*)\b/g, '$1: $2');
        return `const ${m[1]} = __getMod(${JSON.stringify(key)}).default; const { ${mapped} } = __getMod(${JSON.stringify(key)});`;
      }
      return `const ${trimmed} = __getMod(${JSON.stringify(key)}).default;`;
    }
  );

  // Transform named re-exports or local export lists: export { a, b as c };
  body = body.replace(/^\s*export\s*\{([\s\S]*?)\}\s*(?:from\s+['"](\.\/[^'"]+)['"])?\s*;?/gm, (_, list, fromSpec) => {
    const items = list
      .split(',')
      .map(s => s.trim())
      .filter(Boolean);
    const lines = [];
    for (const item of items) {
      const m = item.match(/^([A-Za-z_$][\w$]*)(?:\s+as\s+([A-Za-z_$][\w$]*))?$/);
      if (!m) continue;
      const local = m[1];
      const out = m[2] || local;
      if (fromSpec) {
        lines.push(`__exports[${JSON.stringify(out)}] = __getMod(${JSON.stringify(normalizeModKey(fromSpec))})[${JSON.stringify(local)}];`);
      } else {
        extraAssignments.push(`__exports[${JSON.stringify(out)}] = ${local};`);
      }
    }
    return lines.join('\n');
  });

  // Transform export default
  body = body.replace(/^\s*export\s+default\s+/gm, '__exports.default = ');

  // Transform export [async] function/class/const/let/var NAME
  body = body.replace(
    /^(\s*)export\s+(async\s+)?(function\*?|class|const|let|var)\s+([A-Za-z_$][\w$]*)/gm,
    (_, indent, asyncKw, decl, name) => {
      exported.add(name);
      return `${indent}${asyncKw || ''}${decl} ${name}`;
    }
  );

  const exportLines = [
    ...[...exported].map(name => `__exports[${JSON.stringify(name)}] = ${name};`),
    ...extraAssignments,
  ];
  const rawFactory = `__MOD_FNS[${JSON.stringify(normalizeModKey(file))}] = function(__exports) {\n${body}\n${exportLines.join('\n')}\nreturn __exports;\n};`;
  return compactSafeJS(rawFactory);
}

function getCompiledModuleFactory(rel, mtime) {
  const hit = modFactoryCache.get(rel);
  if (hit && hit.mtime === mtime) return hit.code;
  const code = transformEsmToFactory(rel, read(rel));
  modFactoryCache.set(rel, { mtime, code });
  return code;
}

export function bundleBrowserModules(entryFiles = DEFAULT_BROWSER_MODULES) {
  const ordered = [];
  const visited = new Set();

  function visit(file) {
    const rel = file.replace(/^\.\//, '');
    if (visited.has(rel)) return;
    if (!hasFile(rel)) return;
    visited.add(rel);
    const src = readCached(rel);
    if (/\bfrom\s+['"]node:|import\s*\(\s*['"]node:/.test(src)) {
      throw new Error(`Browser-bundled module "${rel}" must not import node:* modules`);
    }
    for (const m of src.matchAll(/^\s*(?:import|export)[\s\S]*?\bfrom\s+['"](\.\/[^'"]+)['"]/gm)) {
      visit(m[1]);
    }
    ordered.push(rel);
  }

  for (const f of entryFiles) visit(f);
  const mtimes = ordered.map(f => mtimeOf(f));
  const sig = ordered.map((f, idx) => `${f}:${mtimes[idx]}`).join('|');
  if (bundleCache.has(sig)) return bundleCache.get(sig);

  // Lazy on-demand module instantiation: zero engine factory execution at HTML boot!
  const chunks = [
    'const __MOD_FNS=Object.create(null),__MODS=Object.create(null),__EMPTY=Object.freeze({});' +
      'function __getMod(k){if(Object.hasOwn(__MODS,k))return __MODS[k];const f=__MOD_FNS[k];if(!f)return __EMPTY;const e=Object.create(null);__MODS[k]=e;return __MODS[k]=f(e)||e;}',
  ];
  for (let idx = 0; idx < ordered.length; idx++) {
    chunks.push(getCompiledModuleFactory(ordered[idx], mtimes[idx]));
  }
  chunks.push(
    `const NMR_LAB={};Object.defineProperties(NMR_LAB,{` +
      `dsp:{enumerable:true,get(){return __getMod('./dsp.mjs')}},` +
      `predictor:{enumerable:true,get(){return __getMod('./predictor.mjs')}},` +
      `stereo:{enumerable:true,get(){return __getMod('./stereo.mjs')}},` +
      `journal:{enumerable:true,get(){return __getMod('./journal-exporters.mjs')}},` +
      `_has:{value:Object.freeze({dsp:!!__MOD_FNS['./dsp.mjs'],predictor:!!__MOD_FNS['./predictor.mjs'],stereo:!!__MOD_FNS['./stereo.mjs'],journal:!!__MOD_FNS['./journal-exporters.mjs']})}` +
      `});Object.freeze(NMR_LAB);`
  );
  const out = chunks.join('\n');
  bundleCache.clear();
  bundleCache.set(sig, out);
  return out;
}

function ledgerFor(rows) {
  const ledger = Object.create(null);
  for (const row of rows) {
    if (!row.peak) continue;
    const entry = (ledger[row.peak] ??= { shift: null, j: [] });
    const mark = { status: row.status, sources: row.src.map(index => index + 1) };
    if (row.what.startsWith('J ')) entry.j.push(mark);
    else entry.shift = mark;
  }
  return ledger;
}

function forPlayer(sp) {
  if (sp.kind === '2d' || sp.kind === 'ir' || sp.kind === 'ms') return sp;
  const peaks = sp.peaks.map(p => {
    if (!p.span) return p;
    const span = [Math.max(...p.span), Math.min(...p.span)];
    return { ...p, span, ppm: p.ppm ?? (span[0] + span[1]) / 2 };
  });
  return { ...sp, peaks };
}

function compactPlayerHtml(rawHtml) {
  const scriptOpen = rawHtml.lastIndexOf('<script>');
  const scriptClose = rawHtml.lastIndexOf('</script>');
  if (scriptOpen < 0 || scriptClose < scriptOpen) return rawHtml;
  const headAndBody = rawHtml
    .slice(0, scriptOpen)
    .replace(/>\s+</g, '><')
    .replace(/<style>\s*\/\*__STYLE__\*\/\s*<\/style>/, '<style>/*__STYLE__*/</style>')
    .replace(
      /<script id="walkthrough-data" type="application\/json">\s*__PAYLOAD__\s*<\/script>/,
      '<script id="walkthrough-data" type="application/json">__PAYLOAD__</script>'
    )
    .trim();
  const scriptBody = rawHtml.slice(scriptOpen + 8, scriptClose);
  const tail = rawHtml.slice(scriptClose);
  // Split around /*__...__*/ placeholders so each static JS segment compacts safely.
  const parts = scriptBody.split(/(\/\*__[A-Z0-9_]+__\*\/)/g);
  const compactedScript = parts
    .map(seg => (/^\/\*__[A-Z0-9_]+__\*\/$/.test(seg) ? '\n' + seg + '\n' : compactSafeJS(seg)))
    .join('');
  return headAndBody + '<script>' + compactedScript + tail;
}

function getCompiledTemplate(lite) {
  const hasLabCss = !lite && hasFile('lab.css');
  const hasLabJs = !lite && hasFile('lab.js');
  const sigParts = [
    lite ? '1' : '0',
    mtimeOf('player.html'),
    mtimeOf('player.css'),
    mtimeOf('plots.js'),
    mtimeOf('panels.js'),
    hasLabCss ? mtimeOf('lab.css') : 0,
    hasLabJs ? mtimeOf('lab.js') : 0,
  ];
  if (!lite) {
    for (const f of DEFAULT_BROWSER_MODULES) sigParts.push(mtimeOf(f));
  }
  const sig = sigParts.join('|');
  const key = lite ? 'lite' : 'full';
  const hit = templateCache.get(key);
  if (hit && hit.sig === sig) return hit.tpl;

  const styleText =
    readCached('player.css', compactCSS) + (hasLabCss ? '\n' + readCached('lab.css', compactCSS) : '');
  const enginesText = lite
    ? 'const NMR_LAB=Object.freeze({dsp:{},predictor:{},stereo:{},journal:{},_has:Object.freeze({dsp:false,predictor:false,stereo:false,journal:false})});'
    : bundleBrowserModules();
  const plotsText = readCached('plots.js', compactSafeJS);
  const panelsText = readCached('panels.js', compactSafeJS);
  const labText = hasLabJs ? readCached('lab.js', compactSafeJS) : '';

  const assembled = readCached('player.html', compactPlayerHtml)
    .replace('/*__STYLE__*/', () => styleText)
    .replace('/*__ENGINES__*/', () => enginesText)
    .replace('/*__PLOTS__*/', () => plotsText)
    .replace('/*__PANELS__*/', () => panelsText)
    .replace('/*__LAB__*/', () => labText);

  const titlePos = assembled.indexOf('__TITLE__');
  const payloadPos = assembled.indexOf('__PAYLOAD__');
  const tpl =
    titlePos >= 0 && payloadPos > titlePos
      ? {
          fast: true,
          preTitle: assembled.slice(0, titlePos),
          midPayload: assembled.slice(titlePos + 9, payloadPos),
          postPayload: assembled.slice(payloadPos + 11),
        }
      : { fast: false, assembled };
  templateCache.set(key, { sig, tpl });
  return tpl;
}

export function build(spec, { format = 'artifact', strict = false, lite = false } = {}) {
  if (!['standalone', 'artifact'].includes(format)) throw new Error('format must be standalone or artifact');
  const { errors, warnings, provenance, diagnostics, chemistry: chemSummary } = validate(spec, { strict });
  if (errors.length)
    throw Object.assign(new Error('Invalid walkthrough spec:\n- ' + errors.join('\n- ')), {
      errors,
      warnings,
      diagnostics,
    });
  const { rows, summary } = provenance;
  const data = {
    ...spec,
    spectra: spec.spectra.map(forPlayer),
    _prov: { ledger: ledgerFor(rows), summary, fields: rows.filter(r => !r.peak), warnings },
  };
  const title = inLang(spec.shortTitle || spec.title, spec.lang === 'zh' ? 'zh' : 'en');
  const serialized = JSON.stringify(data).replace(/</g, '\\u003c');
  const tpl = getCompiledTemplate(lite);
  let html = tpl.fast
    ? tpl.preTitle + esc(title) + tpl.midPayload + serialized + tpl.postPayload
    : tpl.assembled.replace(/__TITLE__|__PAYLOAD__/g, marker => (marker === '__TITLE__' ? esc(title) : serialized));
  if (format === 'standalone') {
    const lang = spec.lang === 'en' ? 'en' : 'zh';
    html = `<!doctype html>\n<html lang="${lang}">\n` + html + '\n</html>\n';
  }
  return { html, warnings, provenance: summary, chemistry: chemSummary, handover: handover(spec, summary) };
}

export function handover(spec, summary = audit(spec).summary) {
  if (!spec.sources?.length)
    return {
      zh: '这份讲解没有列出数据来源，所有数值均待核对。',
      en: 'No sources were supplied. All values need review.',
    };
  const names = lang =>
    spec.sources
      .slice(0, 2)
      .map(q => inLang(q.label || q.url, lang))
      .join(lang === 'zh' ? '、' : ' and ');
  const labels = {
    measured: ['项数字匹配', 'numeric matches'],
    derived: ['项频率换算', 'inferred frequencies'],
    paired: ['对二维坐标匹配', 'matched 2D pairs'],
    experiment: ['个相关峰仅注明实验', '2D peaks with experiment-level evidence only'],
    attributed: ['项仅指定来源', 'manual attributions'],
    estimate: ['项估计值（≈）', 'estimates (≈)'],
    expected: ['个预期峰（*）', 'expected peaks (*)'],
    unmatched: ['项未匹配', 'unmatched entries'],
  };
  const counts = lang =>
    Object.keys(labels)
      .filter(k => summary[k])
      .map(k => {
        let name = labels[k][lang === 'zh' ? 0 : 1];
        if (lang === 'en' && summary[k] === 1)
          name = name
            .replace('matches', 'match')
            .replace('frequencies', 'frequency')
            .replace('pairs', 'pair')
            .replace('peaks', 'peak')
            .replace('attributions', 'attribution')
            .replace('estimates', 'estimate')
            .replace('entries', 'entry');
        return summary[k] + ' ' + name;
      })
      .join(lang === 'zh' ? '，' : ', ');
  const n = spec.sources.length;
  return {
    zh:
      (spec.unverified ? '数据未经核实。' : '') +
      `依据 ${names('zh')}${n > 2 ? ' 等' : ''}（共 ${n} 个来源）。${counts('zh') || '没有可核对的条目'}。归属仍需人工判断。`,
    en:
      (spec.unverified ? 'Unverified data. ' : '') +
      `Using ${names('en')}${n > 2 ? ' and others' : ''} (${n} source${n > 1 ? 's' : ''}). ${counts('en') || 'No entries to check'}. Review assignments separately.`,
  };
}
