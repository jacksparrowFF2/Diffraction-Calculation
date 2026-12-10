// Write an uncompressed ZIP for the small, self-contained Excel export.
function storeWorkbook(parts) {
  const encoder = new TextEncoder();
  const crcTable = Uint32Array.from({length: 256}, (_, byte) => {
    for (let bit = 0; bit < 8; bit++) byte = (byte >>> 1) ^ (byte & 1 ? 0xedb88320 : 0);
    return byte;
  });
  const local = [];
  const directory = [];
  let offset = 0;
  let directorySize = 0;

  for (const [path, xml] of Object.entries(parts)) {
    const name = encoder.encode(path);
    const data = encoder.encode(xml);
    let crc = 0xffffffff;
    for (const byte of data) crc = (crc >>> 8) ^ crcTable[(crc ^ byte) & 255];
    crc ^= 0xffffffff;

    const header = new DataView(new ArrayBuffer(30));
    header.setUint32(0, 0x04034b50, true);
    header.setUint16(4, 20, true);
    header.setUint16(12, 33, true); // DOS date: 1980-01-01
    header.setUint32(14, crc, true);
    header.setUint32(18, data.length, true);
    header.setUint32(22, data.length, true);
    header.setUint16(26, name.length, true);
    local.push(header.buffer, name, data);

    const entry = new DataView(new ArrayBuffer(46));
    entry.setUint32(0, 0x02014b50, true);
    entry.setUint16(4, 20, true);
    new Uint8Array(entry.buffer, 6, 26).set(new Uint8Array(header.buffer, 4, 26));
    entry.setUint32(42, offset, true);
    directory.push(entry.buffer, name);
    offset += header.byteLength + name.length + data.length;
    directorySize += entry.byteLength + name.length;
  }

  const end = new DataView(new ArrayBuffer(22));
  end.setUint32(0, 0x06054b50, true);
  end.setUint16(8, directory.length / 2, true);
  end.setUint16(10, directory.length / 2, true);
  end.setUint32(12, directorySize, true);
  end.setUint32(16, offset, true);
  return new Blob([...local, ...directory, end.buffer], {
    type: 'application/vnd.openxmlformats-officedocument.spreadsheetml.sheet',
  });
}

function metricsWorkbook(headers, rows, percentColumns) {
  const sheetNs = 'http://schemas.openxmlformats.org/spreadsheetml/2006/main';
  const officeNs = 'http://schemas.openxmlformats.org/officeDocument/2006/relationships';
  const packageNs = 'http://schemas.openxmlformats.org/package/2006';
  const contentType = 'application/vnd.openxmlformats-officedocument.spreadsheetml';
  const escape = value => Array.from(value).filter(char =>
    char === '\t' || char === '\n' || char === '\r' || /^[\x20-\uD7FF\uE000-\uFFFD\u{10000}-\u{10FFFF}]$/u.test(char)
  ).join('').replaceAll('&', '&amp;').replaceAll('<', '&lt;').replaceAll('>', '&gt;');
  const letter = index => String.fromCharCode(65 + index);
  const content = [headers, ...rows].map((values, i) => {
    const row = i + 1;
    const cells = values.map((value, column) => {
      const ref = `${letter(column)}${row}`;
      if (typeof value === 'string') {
        return `<c r="${ref}" t="inlineStr"><is><t xml:space="preserve">${escape(value)}</t></is></c>`;
      }
      if (!Number.isFinite(value)) return '';
      return `<c r="${ref}"${percentColumns.has(column) ? ' s="1"' : ''}><v>${value}</v></c>`;
    }).join('');
    return `<row r="${row}">${cells}</row>`;
  }).join('');
  const columns = headers.map((label, i) => {
    const width = [...label].reduce((sum, char) => sum + (char.codePointAt(0) > 255 ? 2 : 1), 4);
    return `<col min="${i + 1}" max="${i + 1}" width="${Math.max(i ? 15 : 32, width)}" customWidth="1"/>`;
  }).join('');
  return storeWorkbook({
    '[Content_Types].xml': `<Types xmlns="${packageNs}/content-types">
      <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
      <Default Extension="xml" ContentType="application/xml"/>
      <Override PartName="/xl/workbook.xml" ContentType="${contentType}.sheet.main+xml"/>
      <Override PartName="/xl/worksheets/sheet1.xml" ContentType="${contentType}.worksheet+xml"/>
      <Override PartName="/xl/styles.xml" ContentType="${contentType}.styles+xml"/>
    </Types>`,
    '_rels/.rels': `<Relationships xmlns="${packageNs}/relationships">
      <Relationship Id="rId1" Type="${officeNs}/officeDocument" Target="xl/workbook.xml"/>
    </Relationships>`,
    'xl/workbook.xml': `<workbook xmlns="${sheetNs}" xmlns:r="${officeNs}">
      <bookViews><workbookView/></bookViews>
      <sheets><sheet name="指标表" sheetId="1" r:id="rId1"/></sheets>
    </workbook>`,
    'xl/_rels/workbook.xml.rels': `<Relationships xmlns="${packageNs}/relationships">
      <Relationship Id="rId1" Type="${officeNs}/worksheet" Target="worksheets/sheet1.xml"/>
      <Relationship Id="rId2" Type="${officeNs}/styles" Target="styles.xml"/>
    </Relationships>`,
    'xl/styles.xml': `<styleSheet xmlns="${sheetNs}">
      <fonts count="1"><font><sz val="11"/><name val="Calibri"/></font></fonts>
      <fills count="2"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill></fills>
      <borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>
      <cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>
      <cellXfs count="2">
        <xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>
        <xf numFmtId="10" fontId="0" fillId="0" borderId="0" xfId="0" applyNumberFormat="1"/>
      </cellXfs>
      <cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles>
    </styleSheet>`,
    'xl/worksheets/sheet1.xml': `<worksheet xmlns="${sheetNs}">
      <sheetViews><sheetView workbookViewId="0"><pane ySplit="1" topLeftCell="A2" activePane="bottomLeft" state="frozen"/></sheetView></sheetViews>
      <cols>${columns}</cols><sheetData>${content}</sheetData>
      <autoFilter ref="A1:${letter(headers.length - 1)}${rows.length + 1}"/>
    </worksheet>`,
  });
}
